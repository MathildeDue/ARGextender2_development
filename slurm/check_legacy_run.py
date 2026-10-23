"""Check legacy harness runs for the M1 acceptance criteria (plan §15).

For every run prefix given: the four legacy outputs exist, the seed ARG is in
at least one output contig, and the run manifest is complete (exit code,
pinned tool versions from the named environment, input and script checksums,
resources, host, Slurm job and git commit; for instrumented runs, one
rounds.tsv row per legacy iteration). With --plain and --instrumented, the
two runs' four outputs must be identical (compressed files compared after
decompression).

Writes a JSON report and exits 1 if any check fails.

Usage:
  python check_legacy_run.py --plain P1 --instrumented P2 --db DB --gene pan_27 \
      --env-prefix ENV --expect-kma 1.4.9 --expect-spades 3.15.5 --report out.json
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path
from typing import Any

OUTPUT_SUFFIXES = (".fasta", ".gfa", ".frag.gz", ".frag_raw.gz")
COMPLEMENT = str.maketrans("ACGTacgt", "TGCAtgca")


def read_fasta(path: Path) -> dict[str, str]:
    seqs: dict[str, list[str]] = {}
    name = None
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            name = line[1:].split()[0]
            seqs[name] = []
        elif name is not None:
            seqs[name].append(line.strip())
    return {k: "".join(v).upper() for k, v in seqs.items()}


def content(path: Path) -> bytes:
    data = path.read_bytes()
    return gzip.decompress(data) if path.suffix == ".gz" else data


class Checks:
    def __init__(self) -> None:
        self.results: list[dict[str, Any]] = []

    def add(self, name: str, ok: bool, detail: Any = None) -> None:
        self.results.append({"check": name, "ok": bool(ok), "detail": detail})
        print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f": {detail}" if detail not in (None, "") else ""))

    @property
    def ok(self) -> bool:
        return all(r["ok"] for r in self.results)


def check_outputs(c: Checks, label: str, prefix: Path, gene: str) -> None:
    for suffix in OUTPUT_SUFFIXES:
        path = Path(f"{prefix}{suffix}")
        c.add(f"{label}: output {suffix} exists", path.is_file(), str(path))
    fasta = Path(f"{prefix}.fasta")
    if fasta.is_file():
        contigs = read_fasta(fasta)
        rc = gene.translate(COMPLEMENT)[::-1]
        hits = [n for n, s in contigs.items() if gene in s or rc in s]
        c.add(f"{label}: seed ARG in >= 1 output contig", bool(hits), f"{len(hits)} of {len(contigs)} contigs")


def get(d: Any, *keys: str) -> Any:
    for key in keys:
        if not isinstance(d, dict) or key not in d:
            return None
        d = d[key]
    return d


def check_manifest(
    c: Checks, label: str, prefix: Path, env_prefix: Path, expected: dict[str, str], instrumented: bool, repo: Path
) -> None:
    path = Path(f"{prefix}.run_manifest.json")
    if not path.is_file():
        c.add(f"{label}: manifest exists", False, str(path))
        return
    m = json.loads(path.read_text())
    c.add(f"{label}: manifest schema 3", m.get("schema") == 3, m.get("schema"))
    c.add(f"{label}: exit code 0", m.get("exit_code") == 0, m.get("exit_code"))
    c.add(f"{label}: command recorded", bool(m.get("command")))
    c.add(
        f"{label}: environment = named prefix",
        get(m, "environment", "prefix") == str(env_prefix.resolve()),
        get(m, "environment", "prefix"),
    )
    for tool in ("perl", "kma", "spades.py"):
        rec = get(m, "tools", tool) or {}
        complete = all(rec.get(k) for k in ("path", "version", "sha256"))
        inside = str(rec.get("path", "")).startswith(str(env_prefix.resolve()))
        c.add(f"{label}: tool {tool} path/version/sha256 from the environment", complete and inside, rec.get("path"))
    for tool, version in expected.items():
        c.add(f"{label}: {tool} version {version}", get(m, "tools", tool, "version") == version)
    c.add(f"{label}: script checksum", bool(get(m, "script", "sha256")))
    c.add(f"{label}: instrumented flag = {instrumented}", get(m, "script", "instrumented") is instrumented)
    reads = get(m, "inputs", "reads") or []
    c.add(
        f"{label}: input checksums",
        bool(get(m, "inputs", "db", "sha256")) and bool(reads) and all(r.get("sha256") for r in reads),
    )
    res = m.get("resources") or {}
    c.add(
        f"{label}: resources (wall, CPU, peak RSS)",
        all(k in res for k in ("wall_seconds", "cpu_seconds", "peak_rss_kb")),
        res,
    )
    c.add(
        f"{label}: host (hostname, CPU model)",
        bool(get(m, "host", "hostname")) and bool(get(m, "host", "cpu_model")),
        m.get("host"),
    )
    job = os.environ.get("SLURM_JOB_ID")
    if job:
        c.add(f"{label}: Slurm job ID {job}", get(m, "slurm", "job_id") == job, m.get("slurm"))
    head = subprocess.run(["git", "-C", str(repo), "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
    c.add(f"{label}: git commit = HEAD", get(m, "source", "commit") == head, get(m, "source", "commit"))
    dirty = get(m, "source", "dirty")
    tree = {False: "clean", True: "uncommitted changes to tracked files"}.get(dirty, "unknown")
    c.add(f"{label}: source tree clean at run time", dirty is False, tree)
    for suffix in OUTPUT_SUFFIXES:
        rec = get(m, "outputs", suffix)
        out = Path(f"{prefix}{suffix}")
        ok = bool(rec) and out.is_file() and rec.get("sha256") == hashlib.sha256(out.read_bytes()).hexdigest()
        c.add(f"{label}: manifest output record {suffix} matches file", ok)
    if instrumented:
        rounds = Path(f"{prefix}.rounds.tsv")
        rows = len(rounds.read_text().splitlines()) - 1 if rounds.is_file() else -1
        reported = m.get("legacy_reported_iterations")
        ok = rows >= 1 and rows == m.get("iterations_run") and reported is not None and rows == reported + 1
        c.add(
            f"{label}: rounds.tsv one row per legacy iteration",
            ok,
            f"rows={rows}, iterations_run={m.get('iterations_run')}, reported={reported}",
        )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--plain", type=Path, help="prefix of the unmodified run")
    parser.add_argument("--instrumented", type=Path, help="prefix of the instrumented run")
    parser.add_argument("--db", type=Path, required=True, help="database FASTA holding the seed gene")
    parser.add_argument("--gene", required=True, help="seed gene ID expected in an output contig")
    parser.add_argument("--env-prefix", type=Path, required=True)
    parser.add_argument("--expect-kma", required=True)
    parser.add_argument("--expect-spades", required=True)
    parser.add_argument("--repo", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument("--report", type=Path, required=True)
    args = parser.parse_args()
    if args.plain is None and args.instrumented is None:
        parser.error("give --plain and/or --instrumented")

    gene = read_fasta(args.db)[args.gene]
    expected = {"kma": args.expect_kma, "spades.py": args.expect_spades}
    c = Checks()
    runs = [(n, p, n == "instrumented") for n, p in (("plain", args.plain), ("instrumented", args.instrumented)) if p]
    for label, prefix, instrumented in runs:
        check_outputs(c, label, prefix, gene)
        check_manifest(c, label, prefix, args.env_prefix, expected, instrumented, args.repo)
    if args.plain and args.instrumented:
        for suffix in OUTPUT_SUFFIXES:
            a, b = Path(f"{args.plain}{suffix}"), Path(f"{args.instrumented}{suffix}")
            same = a.is_file() and b.is_file() and content(a) == content(b)
            c.add(f"plain = instrumented: {suffix}", same)

    args.report.write_text(json.dumps({"ok": c.ok, "checks": c.results}, indent=2) + "\n")
    print(f"\n{'ALL CHECKS PASSED' if c.ok else 'SOME CHECKS FAILED'}; report: {args.report}")
    sys.exit(0 if c.ok else 1)


if __name__ == "__main__":
    main()
