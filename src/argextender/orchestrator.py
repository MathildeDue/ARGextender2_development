"""The ARGextender 2.0 workflow, M3 scope: profile `compat`, schedule A, legacy scaffold targets (plan §6).

One round = KMA recruitment of all input reads against the current targets,
mate rescue, SPAdes assembly of the round's reads, and selection of the
scaffolds with a hit to the selection database (the run's initial targets, as
in targetAsm.pl). Under schedule A the pool is reset after every assembly.
Rounds are counted explicitly; stopping follows `argextender.stop`.

Initial targets are either a FASTA (`targets`; parity with targetAsm.pl) or
every reference in ARGprofiler's unfiltered `mapstat` + `panres` (D2, D52). With an
annotation database (default: PanRes when seeds are detected references), the
final contigs are mapped against it for `.frag(_raw).gz` (D34).

Intentional improvements over targetAsm.pl (approved, plan D47; M3 plan §1):
mates are paired by record position after input validation; an empty
singletons file is accepted; the four final outputs come from one round (the
last with an assembly and a selection run, D17), recorded in the manifest.

Checkpoints: after every completed round `checkpoint.json` records the
config, tool versions and checksums, input and internal-read checksums, the
source commit, each completed round (counters, provenance, file checksums)
and the stop state. `resume` refuses to continue if any of these differ,
discards a round that was interrupted, and continues from the last completed
round, so a resumed run gives the same outputs as an uninterrupted one.
"""

from __future__ import annotations

import datetime as dt
import gzip
import json
import os
import platform
import resource
import shutil
import sys
import time
from dataclasses import asdict
from pathlib import Path
from typing import Any

from argextender import __version__
from argextender.arg_hits import find_arg_hits, write_arg_hits
from argextender.assemble.spades import Assembly, LegacySpades
from argextender.config import RunConfig, upgrade_config
from argextender.errors import ConfigError, InputError, ToolNotFoundError
from argextender.extract.scaffolds import LegacyScaffoldSelection, Selection
from argextender.fastq import parse_internal_id
from argextender.graph.bandage import TOOLS as BANDAGE_TOOLS
from argextender.graph.bandage import VERSIONS as BANDAGE_VERSIONS
from argextender.graph.bandage import BandageReduce
from argextender.graph.graph_selection import GraphTargets
from argextender.legacy.harness import git_info, host_info, slurm_info
from argextender.readstore import ReadStore, open_store, reopen_store
from argextender.recruit.kma import Kma, frag_query_names, sum_read_count_aln
from argextender.runio import EventLog, HistoryEntry, RoundRow, fasta_stats, write_history, write_rounds
from argextender.stop import StopState
from argextender.targets import (
    detected_references,
    read_fasta_records,
    read_mapstat,
    seed_statistics,
    select_seeds,
    write_seed_statistics,
    write_seeds,
)
from argextender.tools import parse_version, require_tool, sha256_file, tool_version

MANIFEST_SCHEMA = 2
CHECKPOINT_SCHEMA = 1
OUTPUT_SUFFIXES = (".fasta", ".gfa", ".frag.gz", ".frag_raw.gz")
TOOLS = ("kma", "spades.py")


def resolve_tools(
    prefix: Path | None, expected: dict[str, str], bandage: bool = False, bandage_prefix: Path | None = None
) -> dict[str, dict[str, Any]]:
    """kma and spades.py from `prefix/bin` (or PATH if no prefix), with version checks; with `bandage` also
    Bandage, blastn and makeblastdb from `bandage_prefix/bin` (or PATH), expected at the pinned versions."""
    wanted = [(name, prefix) for name in TOOLS] + [(name, bandage_prefix) for name in BANDAGE_TOOLS if bandage]
    tools: dict[str, dict[str, Any]] = {}
    for name, pre in wanted:
        bin_dir = pre / "bin" if pre is not None else None
        try:
            path = require_tool(name, bin_dir)
        except ToolNotFoundError as exc:
            if name not in BANDAGE_TOOLS:
                raise
            raise ToolNotFoundError(
                f"{exc} Graph targets (D56) need Bandage and BLAST+: give --bandage-prefix (the "
                "argextender-bandage environment)."
            ) from None
        line = tool_version(name, path, bin_dir)
        tools[name] = {"path": path, "version_line": line, "version": parse_version(line)}
        tools[name]["sha256"] = sha256_file(Path(path).resolve())
    want = {**BANDAGE_VERSIONS, **expected}
    bad = [
        f"{n} {tools[n]['version']} (expected {want[n]})" for n in tools if n in want and tools[n]["version"] != want[n]
    ]
    if bad:
        raise ConfigError("Tool versions differ from the expected ones: " + ", ".join(bad))
    return tools


def file_record(path: Path) -> dict[str, Any]:
    return {"path": str(path), "bytes": path.stat().st_size, "sha256": sha256_file(path)}


def input_files(cfg: RunConfig) -> dict[str, Path]:
    files = {"reads_1": cfg.reads_1, "reads_2": cfg.reads_2}
    for key in ("singletons", "targets", "mapstat", "panres", "annotation_db"):
        value = getattr(cfg, key)
        if value is not None:
            files[key] = value
    return files


def round_dir(work: Path, rnd: int) -> Path:
    return work / f"round_{rnd:03d}"


def round_valid(rd: Path) -> bool:
    """An assembly with a graph and a selection run: the four outputs can come from this round."""
    graph = rd / "spades" / "assembly_graph_with_scaffolds.gfa"
    return graph.is_file() and graph.stat().st_size > 0 and (rd / "select.kma.frag.gz").is_file()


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
        self.checkpoint: dict[str, Any] = {}
        self.sessions: list[dict[str, Any]] = []

    # --- entry points -------------------------------------------------------------

    def run(self, argv: list[str] | None = None) -> dict[str, Any]:
        """A new run in a fresh work directory."""
        cfg = self.config
        t0 = time.perf_counter()
        self.tools = resolve_tools(cfg.tool_prefix, cfg.expected_versions, cfg.uses_bandage, cfg.bandage_prefix)
        files = input_files(cfg)
        for path in files.values():
            if not path.is_file():
                raise InputError(f"Input file not found: {path}")
        seeds = self.resolve_seeds()
        if self.work.exists():
            raise InputError(f"Work directory {self.work} already exists; choose a new output prefix or resume")
        self.work.mkdir(parents=True)
        cfg.out_prefix.parent.mkdir(parents=True, exist_ok=True)
        events = EventLog(self.work / "events.jsonl")
        self.begin_session(argv, events, resumed=False)
        # validate the inputs and write the internal copies (one pass when streaming)
        reads, internal = open_store(cfg.read_store, cfg.reads_1, cfg.reads_2, cfg.singletons, self.work / "reads")
        events(
            "inputs_validated", pairs=reads.pairs, singletons=reads.singletons, seeds=len(seeds), store=cfg.read_store
        )
        write_seeds(seeds, self.work / "seeds.fasta")
        self.checkpoint = {
            "schema": CHECKPOINT_SCHEMA,
            "config": cfg.model_dump(mode="json"),
            "argextender_version": __version__,
            "source": git_info(),
            "tools": {n: {k: t[k] for k in ("path", "version", "sha256")} for n, t in self.tools.items()},
            "inputs": {k: sha256_file(p) for k, p in files.items()},
            "internal_reads": {m: sha256_file(p) for m, p in internal.items()},
            "seeds_sha256": sha256_file(self.work / "seeds.fasta"),
            "pairs": reads.pairs,
            "singletons": reads.singletons,
            "rounds": [],
            "stop": {"best": 0, "stopped_by": None},
            "finished": False,
            "sessions": self.sessions,
        }
        kma, spades = self.tool_runners()
        (self.work / "db").mkdir()
        if seeds:
            kma.index(self.work / "seeds.fasta", self.work / "db" / "selection")
        self.save_checkpoint()
        if not seeds:  # nothing detected upstream: the pipeline writes empty outputs and does not run
            stop = StopState(cfg.stop_rule, cfg.max_loop_rounds)
            stop.stopped_by = "no_detected_references"
            return self.finish(stop, kma, events, t0)
        loop = self.loop_periodic if cfg.schedule in ("B", "C") else self.loop
        return loop(reads, internal, kma, spades, events, t0, start_round=0, stop=None)

    def resume(self, argv: list[str] | None = None, allow_code_change: bool = False) -> dict[str, Any]:
        """Continue an interrupted run from its last completed round (same config, tools, inputs)."""
        cfg = self.config
        t0 = time.perf_counter()
        path = self.work / "checkpoint.json"
        if not path.is_file():
            raise InputError(f"No checkpoint in {self.work}; nothing to resume")
        self.checkpoint = json.loads(path.read_text())
        self.verify_checkpoint(allow_code_change)
        events = EventLog(self.work / "events.jsonl", append=True)
        self.begin_session(argv, events, resumed=True)
        reads = reopen_store(
            cfg.read_store,
            cfg.reads_1,
            cfg.reads_2,
            cfg.singletons,
            self.checkpoint["pairs"],
            self.checkpoint["singletons"],
        )
        internal = {m: self.work / "reads" / f"reads_internal_{m}.fastq" for m in self.checkpoint["internal_reads"]}
        completed = self.checkpoint["rounds"]
        for rd in sorted(self.work.glob("round_*")):  # a round interrupted mid-way is redone from scratch
            if int(rd.name.split("_")[1]) >= len(completed):
                shutil.rmtree(rd)
                events("discarded_incomplete_round", round=rd.name)
        for entry in completed:
            self.rows.append(RoundRow(**entry["row"]))
            self.load_round_history(round_dir(self.work, entry["round"]))
        stop = StopState(cfg.stop_rule, cfg.max_loop_rounds, self.checkpoint["stop"]["best"])
        stop.stopped_by = self.checkpoint["stop"]["stopped_by"]
        kma, spades = self.tool_runners()
        events("resumed", completed_rounds=len(completed), stopped_by=stop.stopped_by)
        no_seeds = (self.work / "seeds.fasta").stat().st_size == 0
        if self.checkpoint["finished"] or stop.stopped_by is not None or no_seeds:
            if no_seeds:
                stop.stopped_by = "no_detected_references"
            return self.finish(stop, kma, events, t0)
        loop = self.loop_periodic if cfg.schedule in ("B", "C") else self.loop
        return loop(reads, internal, kma, spades, events, t0, start_round=len(completed), stop=stop)

    # --- setup and verification ----------------------------------------------------

    def resolve_seeds(self) -> list[tuple[str, str]]:
        cfg = self.config
        if cfg.targets is not None:
            return read_fasta_records(cfg.targets)
        assert cfg.mapstat is not None and cfg.panres is not None
        return select_seeds(detected_references(cfg.mapstat), cfg.panres)

    def verify_checkpoint(self, allow_code_change: bool) -> None:
        """Refuse to resume unless config, tools, inputs, internal reads (and the source) are unchanged."""
        cp, cfg = self.checkpoint, self.config
        problems = []
        if cp.get("schema") != CHECKPOINT_SCHEMA:
            problems.append(f"checkpoint schema {cp.get('schema')} (expected {CHECKPOINT_SCHEMA})")
        recorded = upgrade_config(cp["config"])  # without the retired graph settings (D56)
        if recorded != cfg.model_dump(mode="json"):
            changed = sorted(k for k, v in cfg.model_dump(mode="json").items() if recorded.get(k) != v)
            problems.append(f"configuration changed ({', '.join(changed)})")
        self.tools = resolve_tools(cfg.tool_prefix, cfg.expected_versions, cfg.uses_bandage, cfg.bandage_prefix)
        for name, rec in cp["tools"].items():
            if self.tools[name]["sha256"] != rec["sha256"] or self.tools[name]["version"] != rec["version"]:
                problems.append(f"{name} executable changed")
        for key, digest in cp["inputs"].items():
            p = input_files(cfg).get(key)
            if p is None or not p.is_file() or sha256_file(p) != digest:
                problems.append(f"input {key} changed or missing")
        for mate, digest in cp["internal_reads"].items():
            p = self.work / "reads" / f"reads_internal_{mate}.fastq"
            if not p.is_file() or sha256_file(p) != digest:
                problems.append(f"internal read copy {mate} changed or missing")
        for entry in cp["rounds"]:
            sel = round_dir(self.work, entry["round"]) / "selected.fasta"
            if not sel.is_file() or sha256_file(sel) != entry["selected_sha256"]:
                problems.append(f"round {entry['round']} files changed or missing")
        source = git_info()
        if not allow_code_change and (
            cp.get("argextender_version") != __version__
            or (cp.get("source") and source and cp["source"].get("commit") != source.get("commit"))
        ):
            problems.append("ARGextender code changed since the run started (use --allow-code-change to override)")
        if problems:
            raise ConfigError("Cannot resume: " + "; ".join(problems))

    def tool_runners(self) -> tuple[Kma, LegacySpades]:
        cfg = self.config
        log = self.work / "tools.log"
        kma = Kma(
            self.tools["kma"]["path"],
            cfg.threads,
            log,
            cfg.kma_index_flags,
            cfg.recruit_flags,
            cfg.kma_select_flags,
            target_index_flags=cfg.target_index_flags,
            env=self.env,
        )
        spades = LegacySpades(self.tools["spades.py"]["path"], cfg.threads, log, cfg.spades_flags, env=self.env)
        return kma, spades

    def bandage_runner(self) -> BandageReduce | None:
        cfg = self.config
        if not cfg.uses_bandage:
            return None
        bin_dir = cfg.bandage_prefix / "bin" if cfg.bandage_prefix is not None else None
        return BandageReduce(self.tools["Bandage"]["path"], bin_dir, cfg.bandage_filter_values, self.work / "tools.log")

    def begin_session(self, argv: list[str] | None, events: EventLog, resumed: bool) -> None:
        session = {
            "started_utc": dt.datetime.now(dt.UTC).isoformat(),
            "argv": argv,
            "resumed": resumed,
            "host": host_info(),
            "slurm": slurm_info(),
            "source": git_info(),
        }
        self.sessions = [*self.checkpoint.get("sessions", []), session]
        self.checkpoint["sessions"] = self.sessions
        events("resume" if resumed else "start", config=self.config.model_dump(mode="json"), argv=argv)

    def save_checkpoint(self) -> None:
        tmp = self.work / "checkpoint.json.tmp"
        tmp.write_text(json.dumps(self.checkpoint, indent=2, default=str) + "\n")
        tmp.replace(self.work / "checkpoint.json")  # atomic: a kill never leaves a half-written checkpoint

    # --- rounds ----------------------------------------------------------------------

    def loop(
        self,
        reads: ReadStore,
        internal: dict[str, Path],
        kma: Kma,
        spades: LegacySpades,
        events: EventLog,
        t0: float,
        start_round: int,
        stop: StopState | None,
    ) -> dict[str, Any]:
        cfg = self.config
        extractor = LegacyScaffoldSelection(kma, self.work / "db" / "selection", cfg.select_from)
        # T: recruit to the ends of the selected contigs (contig_end_bp 0: to the whole contigs, as A)
        end_bp = (cfg.contig_end_bp or None) if cfg.schedule == "T" else None
        next_targets = GraphTargets(cfg.target_source, self.bandage_runner(), self.work / "seeds.fasta", end_bp)
        stop = stop or StopState(cfg.stop_rule, cfg.max_loop_rounds)
        rnd = start_round
        target = self.work / "seeds.fasta" if rnd == 0 else round_dir(self.work, rnd - 1) / "next_targets.fasta"
        while True:
            r_t0 = time.perf_counter()
            result, direct, rescued, pool, readcount, matched = self.round(
                rnd, target, reads, internal, kma, spades, extractor
            )
            # the next round's targets: the selected scaffolds (compat) or the anchored graph components (msg)
            rt = next_targets.build(round_dir(self.work, rnd), result[0], result[1])
            targets_empty = rt.records == 0
            stopping = (
                stop.after_round_zero(targets_empty)
                if rnd == 0
                else stop.after_loop_round(rnd, readcount, targets_empty)
            )
            rd = round_dir(self.work, rnd)
            n_t, bp_t = fasta_stats(target)
            n_sc, bp_sc = fasta_stats(rd / "spades" / "scaffolds.fasta")
            n_sel, bp_sel = fasta_stats(result[1].targets)
            new_direct = sum(1 for k in direct if self.history[k].first_round == rnd)
            new_rescued = sum(1 for k in rescued if self.history[k].first_round == rnd)
            assembly = result[0]
            row = RoundRow(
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
                assembly is not None and assembly.mode is not None,
                (assembly.mode or "") if assembly else "",
                n_sc,
                bp_sc,
                n_sel,
                bp_sel,
                stop.stopped_by or "",
                round(time.perf_counter() - r_t0, 3),
            )
            self.rows.append(row)
            self.checkpoint["rounds"].append(
                {
                    "round": rnd,
                    "valid": round_valid(rd),
                    "selected_sha256": sha256_file(rd / "selected.fasta"),
                    "recruited_sha256": sha256_file(rd / "recruited_reads.txt"),
                    "next_targets_sha256": sha256_file(rt.path),
                    "targets": {k: v for k, v in asdict(rt).items() if k != "path"},
                    "row": asdict(row),
                }
            )
            self.checkpoint["stop"] = {"best": stop.best, "stopped_by": stop.stopped_by}
            self.save_checkpoint()
            events(
                "round_done",
                round=rnd,
                direct=len(direct),
                rescued=len(rescued),
                readcount_aln=readcount,
                selected=n_sel,
                next_targets=rt.source,
                fallback_reason=rt.fallback_reason,
                stopped_by=stop.stopped_by,
            )
            if stopping:
                break
            target = rt.path
            rnd += 1
        return self.finish(stop, kma, events, t0)

    def round(
        self,
        rnd: int,
        target: Path,
        reads: ReadStore,
        internal: dict[str, Path],
        kma: Kma,
        spades: LegacySpades,
        extractor: LegacyScaffoldSelection,
    ) -> tuple[tuple[Assembly | None, Selection], set[tuple[int, str]], set[tuple[int, str]], int, int, int]:
        """One recruitment round; returns ((assembly, selection), direct, rescued, pool, Σ readCountAln, names)."""
        rd = round_dir(self.work, rnd)
        rd.mkdir()
        shutil.copyfile(target, rd / "target.fasta")
        kma.index_targets(rd / "target.fasta", rd / "target_db")
        kma.recruit([internal[m] for m in ("1", "2", "s") if m in internal], rd / "target_db", rd / "recruit")
        frag = rd / "recruit.frag.gz"
        names = frag_query_names(frag) if frag.is_file() else set()
        direct = {parse_internal_id(n) for n in names}
        readcount = sum_read_count_aln(rd / "recruit.mapstat")
        # mate rescue: both mates of every pair with a recruited mate; recruited singletons
        pairs = sorted({i for i, m in direct if m in ("1", "2")})
        singles = sorted(i for i, m in direct if m == "s")
        rescued = {(i, m) for i in pairs for m in ("1", "2") if (i, m) not in direct}
        # the pool for the assembler (original records) and the original names, in one pass when streaming
        if direct:
            found = reads.write_pool(
                pairs,
                singles,
                rd / "pool_1.fq",
                rd / "pool_2.fq",
                rd / "pool_s.fq",
                names_for=self.unknown_names(direct | rescued),
            )
        else:
            found = {}
        name = self.read_names(direct | rescued, found, reads)
        # the original first tokens of the recruited reads, as targetAsm.pl lists them (for parity checks)
        recruited = sorted({name[k] for k in direct})
        (rd / "recruited_reads.txt").write_text("".join(f"{n}\n" for n in recruited))
        new = []
        for key, provenance in [*((k, "direct") for k in sorted(direct)), *((k, "rescued") for k in sorted(rescued))]:
            if key not in self.history:
                i, m = key
                self.history[key] = HistoryEntry(name[key], m, i, rnd, rnd, provenance)
                new.append(self.history[key])
        write_history(new, rd / "history_new.tsv.gz")
        pool = 2 * len(pairs) + len(singles)
        if not direct:
            empty = rd / "selected.fasta"
            empty.write_text("")
            return (None, Selection(empty, None, None, 0)), direct, rescued, 0, readcount, len(names)
        # T: the previous round's complete selected contigs guide the assembly (round 0 has only the seeds)
        trusted = round_dir(self.work, rnd - 1) / "selected.fasta" if self.config.schedule == "T" and rnd else None
        assembly = spades.assemble(rd / "pool_1.fq", rd / "pool_2.fq", rd / "pool_s.fq", rd / "spades", trusted)
        selection = extractor.extract(assembly, rd)
        return (assembly, selection), direct, rescued, pool, readcount, len(names)

    def load_round_history(self, rd: Path) -> None:
        with gzip.open(rd / "history_new.tsv.gz", "rt") as handle:
            next(handle)
            for line in handle:
                read, mate, record, first_round, first_cycle, provenance = line.rstrip("\n").split("\t")
                self.history[(int(record), mate)] = HistoryEntry(
                    read, mate, int(record), int(first_round), int(first_cycle), provenance
                )

    # --- schedules B and C (plan 08): assembly only after scheduled rounds -------------------

    def loop_periodic(
        self,
        reads: ReadStore,
        internal: dict[str, Path],
        kma: Kma,
        spades: LegacySpades,
        events: EventLog,
        t0: float,
        start_round: int,
        stop: StopState | None,
    ) -> dict[str, Any]:
        """Schedules B(N) and C: recruitment every round, assembly only after the scheduled rounds.

        Templates of a round = the cycle-start targets (the seeds, or the targets built from the last
        assembly) plus the whole active pool as read templates (D29). After an assembly the pool is
        reset (D30, B) and the next cycle-start targets are built exactly as under A (graph components
        or scaffolds); C assembles once, after the last round, and builds no intermediate targets.
        The history keeps every read's first round and cycle (D31).
        """
        cfg = self.config
        plan = cfg.schedule_plan
        assert plan is not None  # B and C require fixed-rounds, hence a round limit
        extractor = LegacyScaffoldSelection(kma, self.work / "db" / "selection", cfg.select_from)
        next_targets = GraphTargets(cfg.target_source, self.bandage_runner(), self.work / "seeds.fasta")
        stop = stop or StopState(cfg.stop_rule, cfg.max_loop_rounds)
        cycle_targets, cycle, pool_pairs, pool_singles = self.periodic_state(start_round)
        # D59: the last assembly's selected contigs guide the next assembly (the first one has none)
        last_selected = None
        for r in range(start_round):
            if plan.assemble_after(r + 1):
                last_selected = round_dir(self.work, r) / "selected.fasta"
        rnd = start_round
        while True:
            r_t0 = time.perf_counter()
            k = rnd + 1  # A/B/C numbering
            assemble = plan.assemble_after(k)
            rd = round_dir(self.work, rnd)
            rd.mkdir()
            n_cycle, bp_cycle = fasta_stats(cycle_targets)
            pool_before = 2 * len(pool_pairs) + len(pool_singles)
            self.write_templates(cycle_targets, reads, pool_pairs, pool_singles, rd / "target.fasta")
            kma.index_targets(rd / "target.fasta", rd / "target_db")
            kma.recruit([internal[m] for m in ("1", "2", "s") if m in internal], rd / "target_db", rd / "recruit")
            frag = rd / "recruit.frag.gz"
            names = frag_query_names(frag) if frag.is_file() else set()
            direct = {parse_internal_id(n) for n in names}
            readcount = sum_read_count_aln(rd / "recruit.mapstat")
            pairs = {i for i, m in direct if m in ("1", "2")}
            rescued = {(i, m) for i in pairs for m in ("1", "2") if (i, m) not in direct}
            next_pairs = pool_pairs | pairs
            next_singles = pool_singles | {i for i, m in direct if m == "s"}
            if assemble and next_pairs | next_singles:  # pool and names in one pass when streaming
                found = reads.write_pool(
                    sorted(next_pairs),
                    sorted(next_singles),
                    rd / "pool_1.fq",
                    rd / "pool_2.fq",
                    rd / "pool_s.fq",
                    names_for=self.unknown_names(direct | rescued),
                )
            else:
                found = {}
            name = self.read_names(direct | rescued, found, reads)
            recruited = sorted({name[k] for k in direct})
            (rd / "recruited_reads.txt").write_text("".join(f"{n}\n" for n in recruited))
            new = []
            for key, provenance in [
                *((x, "direct") for x in sorted(direct)),
                *((x, "rescued") for x in sorted(rescued)),
            ]:
                if key not in self.history:
                    i, m = key
                    self.history[key] = HistoryEntry(name[key], m, i, rnd, cycle, provenance)
                    new.append(self.history[key])
            write_history(new, rd / "history_new.tsv.gz")
            pool_pairs, pool_singles = next_pairs, next_singles
            pool = 2 * len(pool_pairs) + len(pool_singles)
            # the round's active pool (before any reset): what an assembly after this round would receive
            (rd / "pool.json").write_text(
                json.dumps({"pairs": sorted(pool_pairs), "singles": sorted(pool_singles)}) + "\n"
            )
            assembly: Assembly | None = None
            selection = Selection(rd / "selected.fasta", None, None, 0)
            rt = None
            if assemble and pool:  # pool FASTQs already written above
                trusted = last_selected if cfg.trusted_contigs else None
                assembly = spades.assemble(rd / "pool_1.fq", rd / "pool_2.fq", rd / "pool_s.fq", rd / "spades", trusted)
                selection = extractor.extract(assembly, rd)
            else:
                (rd / "selected.fasta").write_text("")
            if assemble:
                last_selected = rd / "selected.fasta"
            assembled = assembly is not None and assembly.mode is not None
            round_cycle = cycle
            targets_empty = False
            if assemble:
                cycle += 1  # an assembly closes its cycle
                if plan.name == "B" and k < plan.total_rounds:  # the next cycle-start targets, as under A
                    rt = next_targets.build(rd, assembly, selection)
                    targets_empty = rt.records == 0
                    cycle_targets = rt.path
                    pool_pairs, pool_singles = set(), set()  # D30
            (rd / "pool_after.json").write_text(
                json.dumps({"pairs": sorted(pool_pairs), "singles": sorted(pool_singles)}) + "\n"
            )
            stopping = (
                stop.after_round_zero(targets_empty)
                if rnd == 0
                else stop.after_loop_round(rnd, readcount, targets_empty)
            )
            n_t, bp_t = fasta_stats(rd / "target.fasta")
            n_sc, bp_sc = fasta_stats(rd / "spades" / "scaffolds.fasta")
            n_sel, bp_sel = fasta_stats(selection.targets)
            new_direct = sum(1 for x in direct if self.history[x].first_round == rnd)
            new_rescued = sum(1 for x in rescued if self.history[x].first_round == rnd)
            row = RoundRow(
                rnd,
                round_cycle,
                n_t,
                bp_t,
                len(names),
                len(direct),
                len(rescued),
                new_direct,
                new_rescued,
                pool,
                len(self.history),
                readcount,
                assembled,
                (assembly.mode or "") if assembly else "",
                n_sc,
                bp_sc,
                n_sel,
                bp_sel,
                stop.stopped_by or "",
                round(time.perf_counter() - r_t0, 3),
            )
            self.rows.append(row)
            self.checkpoint["rounds"].append(
                {
                    "round": rnd,
                    "valid": round_valid(rd),
                    "selected_sha256": sha256_file(rd / "selected.fasta"),
                    "recruited_sha256": sha256_file(rd / "recruited_reads.txt"),
                    "next_targets_sha256": sha256_file(rt.path) if rt is not None else None,
                    "targets": {kk: v for kk, v in asdict(rt).items() if kk != "path"} if rt is not None else {},
                    "row": asdict(row),
                    "schedule": {
                        "schedule": plan.label,
                        "recruitment_round": k,
                        "assembly_scheduled": assemble,
                        "assembled": assembled,
                        "cycle": round_cycle,
                        "cycle_target_records": n_cycle,
                        "cycle_target_bp": bp_cycle,
                        "pool_reads_before": pool_before,
                        "pool_reads": pool,
                        "new_reads": len(new),
                        "no_new_reads": not new,
                        "cycle_targets_after": str(cycle_targets),
                        "cycle_after": cycle,
                    },
                }
            )
            self.checkpoint["stop"] = {"best": stop.best, "stopped_by": stop.stopped_by}
            self.save_checkpoint()
            events(
                "round_done",
                round=rnd,
                recruitment_round=k,
                assembled=assembled,
                direct=len(direct),
                rescued=len(rescued),
                pool=pool,
                new_reads=len(new),
                stopped_by=stop.stopped_by,
            )
            if stopping:
                break
            rnd += 1
        return self.finish(stop, kma, events, t0)

    def periodic_state(self, start_round: int) -> tuple[Path, int, set[int], set[int]]:
        """Cycle-start targets, cycle and active pool before round `start_round` (resume: from the last round)."""
        if start_round == 0:
            return self.work / "seeds.fasta", 0, set(), set()
        last = self.checkpoint["rounds"][start_round - 1]["schedule"]
        pool = json.loads((round_dir(self.work, start_round - 1) / "pool_after.json").read_text())
        return Path(last["cycle_targets_after"]), last["cycle_after"], set(pool["pairs"]), set(pool["singles"])

    @staticmethod
    def write_templates(
        cycle_targets: Path, reads: ReadStore, pool_pairs: set[int], pool_singles: set[int], out: Path
    ) -> None:
        """The round's KMA templates: cycle-start targets, then every pool read (both mates; D29)."""
        with out.open("w") as handle:
            handle.write(cycle_targets.read_text())
            reads.write_templates(pool_pairs, pool_singles, handle)

    def unknown_names(self, keys: set[tuple[int, str]]) -> set[tuple[int, str]]:
        """Records whose original name is not yet in the history."""
        return {k for k in keys if k not in self.history}

    def read_names(
        self, keys: set[tuple[int, str]], found: dict[tuple[int, str], str], reads: ReadStore
    ) -> dict[tuple[int, str], str]:
        """Original names of records: from the history, from a pool pass, or (rest) from the store."""
        name = {k: self.history[k].read for k in keys if k in self.history}
        name.update(found)
        missing = keys - name.keys()
        if missing:
            name.update(reads.names(missing))
        return name

    # --- outputs ----------------------------------------------------------------------

    def finish(self, stop: StopState, kma: Kma, events: EventLog, t0: float) -> dict[str, Any]:
        cfg = self.config
        valid = [e["round"] for e in self.checkpoint["rounds"] if e["valid"]]
        from_round = valid[-1] if valid else None
        outputs = self.write_outputs(from_round, kma)
        write_rounds(self.rows, Path(f"{cfg.out_prefix}.rounds.tsv"))
        if cfg.mapstat is not None:  # the seeds' upstream detection statistics (recorded, not used to select)
            write_seed_statistics(
                seed_statistics(cfg.mapstat, read_fasta_records(self.work / "seeds.fasta")),
                Path(f"{cfg.out_prefix}.seeds.tsv"),
            )
        self.write_targets_table(Path(f"{cfg.out_prefix}.targets.tsv"))
        write_history(list(self.history.values()), Path(f"{cfg.out_prefix}.reads_history.tsv.gz"))
        if any("schedule" in e for e in self.checkpoint["rounds"]):
            self.write_schedule_table(Path(f"{cfg.out_prefix}.schedule.tsv"))
        contigs = read_fasta_records(Path(f"{cfg.out_prefix}.fasta"))
        seeds = read_fasta_records(self.work / "seeds.fasta")
        hits = find_arg_hits(contigs, seeds)
        write_arg_hits(hits, Path(f"{cfg.out_prefix}.arg_hits.tsv"))
        self.checkpoint["finished"] = True
        self.checkpoint["stop"] = {"best": stop.best, "stopped_by": stop.stopped_by}
        self.save_checkpoint()
        usage_self = resource.getrusage(resource.RUSAGE_SELF)
        usage_children = resource.getrusage(resource.RUSAGE_CHILDREN)
        self.sessions[-1]["resources"] = {
            "wall_seconds": round(time.perf_counter() - t0, 3),
            "cpu_seconds_self": round(usage_self.ru_utime + usage_self.ru_stime, 3),
            "cpu_seconds_children": round(usage_children.ru_utime + usage_children.ru_stime, 3),
            "peak_rss_kb_self": usage_self.ru_maxrss,
            "peak_rss_kb_children": usage_children.ru_maxrss,
        }
        files = input_files(cfg)
        manifest: dict[str, Any] = {
            "schema": MANIFEST_SCHEMA,
            "kind": "argextender_run",
            "argextender_version": __version__,
            "profile": cfg.profile,
            "schedule": cfg.schedule,
            "started_utc": self.sessions[0]["started_utc"],
            "argv": self.sessions[0]["argv"],
            "resumed": len(self.sessions) > 1,
            "sessions": self.sessions,
            "config": cfg.model_dump(mode="json"),
            "work_dir": str(self.work),
            "tools": self.tools,
            "tool_calls": self.tool_calls(),
            "inputs": {
                # file records under their own key: the counts below once overwrote the singletons record
                "files": {k: file_record(p) for k, p in files.items()},
                "pairs": self.checkpoint["pairs"],
                "singletons": self.checkpoint["singletons"],
                "seeds": [h for h, _ in seeds],
                # the upstream screening that produced the seeds (KMA version, command, database)
                "seed_source": (
                    {"mapstat": str(cfg.mapstat), **read_mapstat(cfg.mapstat)[0]}
                    if cfg.mapstat is not None
                    else {"targets": str(cfg.targets)}
                ),
            },
            "rounds": len(self.rows),
            "loop_rounds": max(len(self.rows) - 1, 0),
            # A/B/C numbering (plan 08 §1): recruitment rounds 1..N = internal rounds 0..N-1
            "recruitment_rounds": len(self.rows),
            "assemble_every": cfg.assemble_every,
            "assembly_rounds": [r.round + 1 for r in self.rows if r.assembled],
            "stopped_by": stop.stopped_by,
            "outputs_from_round": from_round,
            "frag_annotation": "selection run" if cfg.final_annotation_db is None else str(cfg.final_annotation_db),
            "target_source": cfg.target_source,
            "target_fallbacks": [
                {"round": e["round"], "reason": e.get("targets", {}).get("fallback_reason")}
                for e in self.checkpoint["rounds"]
                if e.get("targets", {}).get("fallback_reason")
            ],
            "outputs": outputs,
            "arg_hits": {"rows": len(hits), "file": f"{cfg.out_prefix}.arg_hits.tsv"},
            "platform": {
                "machine": platform.machine(),
                "python": platform.python_version(),
                "executable": sys.executable,
            },
            "host": host_info(),
            "slurm": slurm_info(),
            "source": git_info(),
            "resources": self.sessions[-1]["resources"],
        }
        Path(f"{cfg.out_prefix}.run_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
        events("done", stopped_by=stop.stopped_by, rounds=len(self.rows), outputs_from_round=from_round)
        return manifest

    def write_targets_table(self, path: Path) -> None:
        """Per round: where the next round's targets came from, and why a fallback happened."""
        columns = (
            "round",
            "source",
            "fallback_reason",
            "records",
            "bp",
            "growth_ratio",
            "arg_segments",
            "neighbour_segments",
            "arg_components",
            "excluded_components",
            "excluded_segments",
            "excluded_bp",
            "branching_segments",
            "max_end_degree",
            "max_link_distance",
            "repeat_suspects",
            "ambiguous",
        )
        with path.open("w") as handle:
            handle.write("\t".join(columns) + "\n")
            previous_bp: int | None = None
            for entry in self.checkpoint["rounds"]:
                if "schedule" in entry and not entry.get("targets"):
                    continue  # B/C: no targets were built after this round
                tg = dict(entry.get("targets", {}))
                # growth of the target set relative to the previous round's (runaway-expansion monitor)
                tg["growth_ratio"] = round(tg["bp"] / previous_bp, 3) if previous_bp and "bp" in tg else None
                previous_bp = tg.get("bp") or None
                values = [entry["round"], *(tg.get(c) for c in columns[1:])]
                handle.write(
                    "\t".join("" if v is None else str(int(v) if isinstance(v, bool) else v) for v in values) + "\n"
                )

    def write_schedule_table(self, path: Path) -> None:
        """B/C: per recruitment round (1-based), whether it assembled, its cycle, templates and pool growth."""
        columns = (
            "recruitment_round",
            "round",
            "schedule",
            "cycle",
            "assembly_scheduled",
            "assembled",
            "cycle_target_records",
            "cycle_target_bp",
            "pool_reads_before",
            "pool_reads",
            "new_reads",
            "no_new_reads",
        )
        with path.open("w") as handle:
            handle.write("\t".join(columns) + "\n")
            for entry in self.checkpoint["rounds"]:
                sc = {**entry["schedule"], "round": entry["round"]}
                values = [sc[c] for c in columns]
                handle.write("\t".join(str(int(v)) if isinstance(v, bool) else str(v) for v in values) + "\n")

    def tool_calls(self) -> dict[str, int]:
        """Commands run per tool over all sessions (from tools.log)."""
        log = self.work / "tools.log"
        lines = (
            [line for line in log.read_text().splitlines() if line.startswith("Running cmd:")] if log.is_file() else []
        )
        return {n: sum(1 for line in lines if line.split("\t", 1)[1].startswith(self.tools[n]["path"])) for n in TOOLS}

    def write_outputs(self, from_round: int | None, kma: Kma) -> dict[str, Any]:
        """The four legacy outputs (D4, D34), all from one round: the last with an assembly and a selection."""
        cfg = self.config
        dest = {s: Path(f"{cfg.out_prefix}{s}") for s in OUTPUT_SUFFIXES}
        if from_round is None:
            for path in dest.values():
                path.write_bytes(b"")
            return {s: file_record(p) for s, p in dest.items()}
        rd = round_dir(self.work, from_round)
        shutil.copyfile(rd / "selected.fasta", dest[".fasta"])
        shutil.copyfile(rd / "spades" / "assembly_graph_with_scaffolds.gfa", dest[".gfa"])
        frag, raw = rd / "select.kma.frag.gz", rd / "select.kma.frag_raw.gz"
        if cfg.final_annotation_db is not None and dest[".fasta"].stat().st_size > 0:
            # D34: the final contigs mapped against the complete database (legacy selection flags)
            ann = self.work / "annotation"
            ann.mkdir(exist_ok=True)
            kma.index(cfg.final_annotation_db.resolve(), ann / "db")
            kma.select(dest[".fasta"], ann / "db", ann / "final")
            frag, raw = ann / "final.frag.gz", ann / "final.frag_raw.gz"
        shutil.copyfile(frag, dest[".frag.gz"])
        if raw.is_file():
            shutil.copyfile(raw, dest[".frag_raw.gz"])
        else:
            dest[".frag_raw.gz"].write_bytes(b"")
        return {s: file_record(p) for s, p in dest.items()}


def run_workflow(config: RunConfig, argv: list[str] | None = None) -> dict[str, Any]:
    return Workflow(config).run(argv)


def resume_workflow(work_dir: Path, argv: list[str] | None = None, allow_code_change: bool = False) -> dict[str, Any]:
    """Resume the run whose work directory is `work_dir` (its config comes from the checkpoint)."""
    path = work_dir / "checkpoint.json"
    if not path.is_file():
        raise InputError(f"No checkpoint in {work_dir}; nothing to resume")
    try:
        raw = upgrade_config(json.loads(path.read_text())["config"])
    except ValueError as exc:
        raise InputError(f"Cannot resume {work_dir}: {exc}") from None
    config = RunConfig.model_validate(raw)
    if config.work_dir.resolve() != work_dir.resolve():
        raise InputError(f"{work_dir} is not the work directory of the run in its checkpoint ({config.work_dir})")
    return Workflow(config).resume(argv, allow_code_change)
