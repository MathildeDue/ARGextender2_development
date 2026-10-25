"""The ARGextender 2.0 workflow, M3 scope: profile `compat`, schedule A, legacy scaffold targets (plan §6).

One round = KMA recruitment of all input reads against the current targets,
mate rescue, SPAdes assembly of the round's reads, and selection of the
scaffolds with a hit to the selection database (the initial targets, as in
targetAsm.pl). Under schedule A the pool is reset after every assembly.
Rounds are counted explicitly; stopping follows `argextender.stop`.

Intentional improvements over targetAsm.pl (approved, plan D47; M3 plan §1): mates are paired by
record position after input validation instead of by name (identical on
consistently named inputs); an empty singletons file is accepted; the loop
stops correctly after a plateau (the stopping-corrected comparator's rule);
the four final outputs always come from one assembly (the last round with an
assembly and a selection run, D17) and the round they come from is recorded.
"""

from __future__ import annotations

import datetime as dt
import json
import os
import platform
import resource
import shutil
import sys
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from argextender import __version__
from argextender.assemble.spades import Assembly, LegacySpades
from argextender.config import RunConfig
from argextender.errors import ConfigError, InputError
from argextender.extract.scaffolds import LegacyScaffoldSelection, Selection
from argextender.fastq import ReadSet, load_reads, parse_internal_id, write_internal_copies, write_records
from argextender.legacy.harness import git_info, host_info, slurm_info
from argextender.recruit.kma import Kma, frag_query_names, sum_read_count_aln
from argextender.runio import EventLog, HistoryEntry, RoundRow, fasta_stats, write_history, write_rounds
from argextender.stop import StopState
from argextender.tools import parse_version, require_tool, sha256_file, tool_version

MANIFEST_SCHEMA = 1
OUTPUT_SUFFIXES = (".fasta", ".gfa", ".frag.gz", ".frag_raw.gz")
TOOLS = ("kma", "spades.py")


def resolve_tools(prefix: Path | None, expected: dict[str, str]) -> dict[str, dict[str, Any]]:
    """kma and spades.py from `prefix/bin` (or PATH if no prefix), with version checks."""
    bin_dir = prefix / "bin" if prefix is not None else None
    tools: dict[str, dict[str, Any]] = {}
    for name in TOOLS:
        path = require_tool(name, bin_dir)
        line = tool_version(name, path, bin_dir)
        tools[name] = {"path": path, "version_line": line, "version": parse_version(line)}
        tools[name]["sha256"] = sha256_file(Path(path).resolve())
    bad = [f"{n} {tools[n]['version']} (expected {v})" for n, v in expected.items() if tools[n]["version"] != v]
    if bad:
        raise ConfigError("Tool versions differ from the expected ones: " + ", ".join(bad))
    return tools


def file_record(path: Path) -> dict[str, Any]:
    return {"path": str(path), "bytes": path.stat().st_size, "sha256": sha256_file(path)}


@dataclass
class RoundResult:
    directory: Path
    assembly: Assembly | None
    selection: Selection

    @property
    def valid(self) -> bool:
        """An assembly with a graph and a selection run: the four outputs can come from this round."""
        return (
            self.assembly is not None
            and self.assembly.graph.is_file()
            and self.assembly.graph.stat().st_size > 0
            and self.selection.frag is not None
        )


class Workflow:
    def __init__(self, config: RunConfig) -> None:
        self.config = config
        self.work = config.work_dir.resolve()
        bin_dir = config.tool_prefix / "bin" if config.tool_prefix is not None else None
        env = dict(os.environ)
        if bin_dir is not None:
            env["PATH"] = f"{bin_dir}{os.pathsep}{env.get('PATH', '')}"
        self.env = env
        self.tools: dict[str, dict[str, Any]] = {}
        self.history: dict[tuple[int, str], HistoryEntry] = {}
        self.rows: list[RoundRow] = []

    def run(self, argv: list[str] | None = None) -> dict[str, Any]:
        cfg = self.config
        started = dt.datetime.now(dt.UTC)
        t0 = time.perf_counter()
        self.tools = resolve_tools(cfg.tool_prefix, cfg.expected_versions)
        inputs = [cfg.reads_1, cfg.reads_2, *([cfg.singletons] if cfg.singletons else []), cfg.targets]
        for path in inputs:
            if not path.is_file():
                raise InputError(f"Input file not found: {path}")
        if self.work.exists():
            raise InputError(f"Work directory {self.work} already exists; choose a new output prefix")
        self.work.mkdir(parents=True)
        cfg.out_prefix.parent.mkdir(parents=True, exist_ok=True)
        log = self.work / "tools.log"
        events = EventLog(self.work / "events.jsonl")
        events("start", config=cfg.model_dump(mode="json"), argv=argv)

        reads = load_reads(cfg.reads_1, cfg.reads_2, cfg.singletons)
        events("inputs_validated", pairs=len(reads.r1), singletons=len(reads.singletons))
        internal = write_internal_copies(reads, self.work / "reads")
        kma = Kma(
            self.tools["kma"]["path"],
            cfg.threads,
            log,
            cfg.kma_index_flags,
            cfg.kma_recruit_flags,
            cfg.kma_select_flags,
            env=self.env,
        )
        spades = LegacySpades(self.tools["spades.py"]["path"], cfg.threads, log, cfg.spades_flags, env=self.env)
        selection_db = self.work / "db" / "selection"
        selection_db.parent.mkdir()
        kma.index(cfg.targets.resolve(), selection_db)
        extractor = LegacyScaffoldSelection(kma, selection_db)

        stop = StopState(cfg.stop_rule, cfg.max_loop_rounds)
        target = cfg.targets.resolve()
        last_valid: tuple[int, RoundResult] | None = None
        rnd = 0
        while True:
            r_t0 = time.perf_counter()
            result, direct, rescued, pool, readcount, matched = self.round(
                rnd, target, reads, internal, kma, spades, extractor
            )
            targets_empty = result.selection.contigs == 0
            stopping = (
                stop.after_round_zero(targets_empty)
                if rnd == 0
                else stop.after_loop_round(rnd, readcount, targets_empty)
            )
            if result.valid:
                last_valid = (rnd, result)
            n_t, bp_t = fasta_stats(target)
            n_sc, bp_sc = fasta_stats(result.assembly.scaffolds) if result.assembly else (0, 0)
            n_sel, bp_sel = fasta_stats(result.selection.targets)
            new_direct = sum(1 for k in direct if self.history[k].first_round == rnd)
            new_rescued = sum(1 for k in rescued if self.history[k].first_round == rnd)
            self.rows.append(
                RoundRow(
                    rnd,
                    rnd,
                    n_t,
                    bp_t,
                    matched,
                    len(direct),
                    len(rescued),
                    new_direct,
                    new_rescued,
                    pool,
                    len(self.history),
                    readcount,
                    result.assembly is not None and result.assembly.mode is not None,
                    (result.assembly.mode or "") if result.assembly else "",
                    n_sc,
                    bp_sc,
                    n_sel,
                    bp_sel,
                    stop.stopped_by or "",
                    round(time.perf_counter() - r_t0, 3),
                )
            )
            events(
                "round_done",
                round=rnd,
                direct=len(direct),
                rescued=len(rescued),
                readcount_aln=readcount,
                selected=n_sel,
                stopped_by=stop.stopped_by,
            )
            if stopping:
                break
            target = result.selection.targets
            rnd += 1

        outputs, from_round = self.write_outputs(last_valid)
        write_rounds(self.rows, Path(f"{cfg.out_prefix}.rounds.tsv"))
        write_history(list(self.history.values()), Path(f"{cfg.out_prefix}.reads_history.tsv.gz"))
        usage_self = resource.getrusage(resource.RUSAGE_SELF)
        usage_children = resource.getrusage(resource.RUSAGE_CHILDREN)
        manifest: dict[str, Any] = {
            "schema": MANIFEST_SCHEMA,
            "kind": "argextender_run",
            "argextender_version": __version__,
            "profile": cfg.profile,
            "schedule": cfg.schedule,
            "started_utc": started.isoformat(),
            "argv": argv,
            "config": cfg.model_dump(mode="json"),
            "work_dir": str(self.work),
            "tools": self.tools,
            "tool_calls": {"kma": len(kma.calls), "spades.py": len(spades.calls)},
            "inputs": {
                "reads": [file_record(p) for p in inputs[:-1]],
                "targets": file_record(cfg.targets),
                "pairs": len(reads.r1),
                "singletons": len(reads.singletons),
            },
            "rounds": len(self.rows),
            "loop_rounds": len(self.rows) - 1,
            "stopped_by": stop.stopped_by,
            "outputs_from_round": from_round,
            "outputs": outputs,
            "platform": {
                "machine": platform.machine(),
                "python": platform.python_version(),
                "executable": sys.executable,
            },
            "host": host_info(),
            "slurm": slurm_info(),
            "source": git_info(),
            "resources": {
                "wall_seconds": round(time.perf_counter() - t0, 3),
                "cpu_seconds_self": round(usage_self.ru_utime + usage_self.ru_stime, 3),
                "cpu_seconds_children": round(usage_children.ru_utime + usage_children.ru_stime, 3),
                "peak_rss_kb_self": usage_self.ru_maxrss,
                "peak_rss_kb_children": usage_children.ru_maxrss,
            },
        }
        Path(f"{cfg.out_prefix}.run_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
        events("done", stopped_by=stop.stopped_by, rounds=len(self.rows), outputs_from_round=from_round)
        return manifest

    def round(
        self,
        rnd: int,
        target: Path,
        reads: ReadSet,
        internal: dict[str, Path],
        kma: Kma,
        spades: LegacySpades,
        extractor: LegacyScaffoldSelection,
    ) -> tuple[RoundResult, set[tuple[int, str]], set[tuple[int, str]], int, int, int]:
        """One recruitment round; returns (result, direct, rescued, pool size, Σ readCountAln, matched names)."""
        rd = self.work / f"round_{rnd:03d}"
        rd.mkdir()
        shutil.copyfile(target, rd / "target.fasta")
        kma.index(rd / "target.fasta", rd / "target_db")
        kma.recruit([internal[m] for m in ("1", "2", "s") if m in internal], rd / "target_db", rd / "recruit")
        frag = rd / "recruit.frag.gz"
        names = frag_query_names(frag) if frag.is_file() else set()
        direct = {parse_internal_id(n) for n in names}
        readcount = sum_read_count_aln(rd / "recruit.mapstat")
        files = reads.files()
        # the original first tokens of the recruited reads, as targetAsm.pl lists them (for parity checks)
        recruited = sorted({files[m][i].name for i, m in direct})
        (rd / "recruited_reads.txt").write_text("".join(f"{n}\n" for n in recruited))

        # mate rescue: both mates of every pair with a recruited mate; recruited singletons
        pairs = sorted({i for i, m in direct if m in ("1", "2")})
        singles = sorted(i for i, m in direct if m == "s")
        rescued = {(i, m) for i in pairs for m in ("1", "2") if (i, m) not in direct}
        for key in sorted(direct):
            self.record(key, files, rnd, "direct")
        for key in sorted(rescued):
            self.record(key, files, rnd, "rescued")
        pool = 2 * len(pairs) + len(singles)
        if not direct:
            empty = rd / "selected.fasta"
            empty.write_text("")
            return RoundResult(rd, None, Selection(empty, None, None, 0)), direct, rescued, 0, readcount, len(names)
        write_records([reads.r1[i] for i in pairs], rd / "pool_1.fq")
        write_records([reads.r2[i] for i in pairs], rd / "pool_2.fq")
        write_records([reads.singletons[i] for i in singles], rd / "pool_s.fq")
        assembly = spades.assemble(rd / "pool_1.fq", rd / "pool_2.fq", rd / "pool_s.fq", rd / "spades")
        selection = extractor.extract(assembly, rd)
        return RoundResult(rd, assembly, selection), direct, rescued, pool, readcount, len(names)

    def record(self, key: tuple[int, str], files: dict[str, list[Any]], rnd: int, provenance: str) -> None:
        if key not in self.history:
            i, m = key
            self.history[key] = HistoryEntry(files[m][i].name, m, i, rnd, rnd, provenance)

    def write_outputs(self, last_valid: tuple[int, RoundResult] | None) -> tuple[dict[str, Any], int | None]:
        """The four legacy outputs (D4, D34), all from one round: the last with an assembly and a selection."""
        prefix = self.config.out_prefix
        dest = {s: Path(f"{prefix}{s}") for s in OUTPUT_SUFFIXES}
        if last_valid is None:
            for path in dest.values():
                path.write_bytes(b"")
            return {s: file_record(p) for s, p in dest.items()}, None
        rnd, result = last_valid
        assert result.assembly is not None and result.selection.frag is not None
        shutil.copyfile(result.selection.targets, dest[".fasta"])
        shutil.copyfile(result.assembly.graph, dest[".gfa"])
        shutil.copyfile(result.selection.frag, dest[".frag.gz"])
        if result.selection.frag_raw is not None:
            shutil.copyfile(result.selection.frag_raw, dest[".frag_raw.gz"])
        else:
            dest[".frag_raw.gz"].write_bytes(b"")
        return {s: file_record(p) for s, p in dest.items()}, rnd


def run_workflow(config: RunConfig, argv: list[str] | None = None) -> dict[str, Any]:
    return Workflow(config).run(argv)
