"""Run the vendored Perl ARGextender reproducibly and record what happened.

The vendored scripts are never modified. Each run copies the selected script
into a fresh work directory (applying the instrumentation patch there when
requested), runs it with the given inputs, copies the four legacy outputs to
the requested prefix, and writes a run manifest.

The tools come from one explicitly named conda environment (`env_prefix`):
perl, kma and spades.py must be in its `bin/`, they are checked against the
expected versions (by default the baseline pins, KMA 1.4.9 and SPAdes 3.15.5)
before the run, and their paths, versions and checksums go into the manifest.
"""

from __future__ import annotations

import datetime as dt
import json
import os
import platform
import re
import shutil
import socket
import subprocess
import time
from collections.abc import Mapping
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from argextender import __version__
from argextender.errors import ConfigError, InputError, IntegrityError, ToolError
from argextender.legacy.trace import parse_trace, write_rounds_tsv
from argextender.tools import parse_version, require_tool, sha256_file, tool_version

# Vendored, unmodified baseline scripts (legacy/SOURCE.md, legacy/checksums.sha256).
SCRIPTS = {
    "human_microbiome": Path("human_microbiome/targetAsm.pl"),
    "original": Path("original/targetAsm.pl"),
}
# Separately named comparators derived from a vendored script (legacy/corrected/README.md). Never the baseline.
COMPARATORS = {
    "human_microbiome_stopfix": Path("corrected/targetAsm_stopfix.pl"),
    # the saturation stop removed: exactly 1 + iter recruitment/assembly rounds (needs iter >= 1)
    "human_microbiome_fixed_rounds": Path("corrected/targetAsm_fixed_rounds.pl"),
}
COMPARATOR_CHECKSUMS = Path("corrected/checksums.sha256")
ALL_SCRIPTS = {**SCRIPTS, **COMPARATORS}
PATCH = Path("patches/keep_intermediates.patch")
OUTPUT_SUFFIXES = (".fasta", ".gfa", ".frag.gz", ".frag_raw.gz")
GNU_TIME = Path("/usr/bin/time")
MANIFEST_SCHEMA = 3
LEGACY_TOOLS = ("perl", "kma", "spades.py")
# Versions pinned by ARGprofiler's env/argextender.yaml (plan D7, D44).
BASELINE_VERSIONS = {"kma": "1.4.9", "spades.py": "3.15.5"}
ENV_PREFIX_VAR = "ARGEXTENDER_LEGACY_ENV"
REPO_ROOT = Path(__file__).resolve().parents[3]
# Slurm variables recorded in the manifest (key in the manifest -> variable).
SLURM_VARS = {
    "job_id": "SLURM_JOB_ID",
    "array_job_id": "SLURM_ARRAY_JOB_ID",
    "array_task_id": "SLURM_ARRAY_TASK_ID",
    "job_name": "SLURM_JOB_NAME",
    "partition": "SLURM_JOB_PARTITION",
    "nodelist": "SLURM_JOB_NODELIST",
    "cpus_on_node": "SLURM_CPUS_ON_NODE",
    "mem_per_node_mb": "SLURM_MEM_PER_NODE",
}


def default_legacy_dir() -> Path:
    """`ARGEXTENDER_LEGACY_DIR`, else `legacy/` at the repository root."""
    env = os.environ.get("ARGEXTENDER_LEGACY_DIR")
    if env:
        return Path(env)
    return REPO_ROOT / "legacy"


def cpu_model(cpuinfo: Path = Path("/proc/cpuinfo")) -> str | None:
    """The first `model name` in /proc/cpuinfo (Linux), else platform.processor() or None."""
    try:
        for line in cpuinfo.read_text().splitlines():
            key, _, value = line.partition(":")
            if key.strip() == "model name" and value.strip():
                return value.strip()
    except OSError:
        pass
    return platform.processor() or None


def host_info(cpuinfo: Path = Path("/proc/cpuinfo")) -> dict[str, Any]:
    """Where the run executed: nodes differ in CPU model, so timings are compared within one node type."""
    try:
        cpus = len(os.sched_getaffinity(0))
    except AttributeError:  # not available on every platform
        cpus = os.cpu_count() or 0
    return {"hostname": socket.gethostname(), "cpu_model": cpu_model(cpuinfo), "cpus_available": cpus}


def slurm_info(environ: Mapping[str, str] | None = None) -> dict[str, str | None] | None:
    """The Slurm job that ran the harness, or None outside Slurm."""
    env = os.environ if environ is None else environ
    if not env.get("SLURM_JOB_ID"):
        return None
    return {key: env.get(var) for key, var in SLURM_VARS.items()}


def git_info(repo: Path = REPO_ROOT) -> dict[str, Any] | None:
    """Commit of the ARGextender source tree and whether tracked files differ from it.

    None if the source is not a git checkout or git is unavailable. Untracked
    files are ignored (run outputs live in git-ignored directories).
    """
    git = shutil.which("git")
    if git is None:
        return None

    def run_git(*args: str) -> str | None:
        proc = subprocess.run([git, "-C", str(repo), *args], capture_output=True, text=True, check=False)
        return proc.stdout.strip() if proc.returncode == 0 else None

    commit = run_git("rev-parse", "HEAD")
    if not commit:
        return None
    status = run_git("status", "--porcelain", "--untracked-files=no")
    return {
        "commit": commit,
        "dirty": None if status is None else bool(status),
        "repository": str(repo),
    }


def read_checksums(legacy_dir: Path, checksum_file: Path = Path("checksums.sha256")) -> dict[str, str]:
    checksums = {}
    for line in (legacy_dir / checksum_file).read_text().splitlines():
        if line.strip():
            digest, name = line.split(maxsplit=1)
            checksums[name.strip()] = digest
    return checksums


def verify_script(legacy_dir: Path, script: str) -> Path:
    """Return the script's path (vendored baseline or comparator) after checking its SHA-256."""
    if script not in ALL_SCRIPTS:
        raise InputError(f"Unknown legacy script '{script}'; choose one of {sorted(ALL_SCRIPTS)}")
    rel = ALL_SCRIPTS[script]
    path = legacy_dir / rel
    checksums = read_checksums(legacy_dir) if script in SCRIPTS else read_checksums(legacy_dir, COMPARATOR_CHECKSUMS)
    expected = checksums.get(rel.as_posix())
    if expected is None or not path.exists():
        raise IntegrityError(f"Vendored script {path} or its checksum is missing")
    actual = sha256_file(path)
    if actual != expected:
        raise IntegrityError(f"Vendored script {path} was modified: SHA-256 {actual}, expected {expected}")
    return path


def build_command(
    perl: str, script: Path, iterations: int, threads: int, output: Path, db: Path, reads: list[Path]
) -> list[str]:
    """The legacy command line: targetAsm.pl iter processes output target read(s)."""
    if not 1 <= len(reads) <= 3:
        raise InputError(f"Expected 1-3 read files (R1 [R2 [singletons]]), got {len(reads)}")
    return [perl, str(script), str(iterations), str(threads), str(output), str(db), *map(str, reads)]


def resolve_toolset(env_prefix: Path, expected: dict[str, str]) -> dict[str, dict[str, Any]]:
    """Locate the legacy tools in `env_prefix/bin` and check their versions.

    Raises ToolNotFoundError if a tool is missing from that environment and
    ConfigError if a version differs from `expected`.
    """
    bin_dir = env_prefix / "bin"
    tools: dict[str, dict[str, Any]] = {}
    for name in LEGACY_TOOLS:
        path = require_tool(name, bin_dir)
        line = tool_version(name, path, bin_dir)
        tools[name] = {
            "path": path,
            "version_line": line,
            "version": parse_version(line),
            "sha256": sha256_file(Path(path).resolve()),
        }
    mismatches = [
        f"{name} {tools[name]['version']} (expected {version})"
        for name, version in expected.items()
        if tools[name]["version"] != version
    ]
    if mismatches:
        raise ConfigError(f"Environment {env_prefix} has " + ", ".join(mismatches))
    return tools


@dataclass
class LegacyRun:
    script: str
    iterations: int
    threads: int
    db: Path
    reads: list[Path]
    out_prefix: Path
    env_prefix: Path
    instrumented: bool = False
    work_dir: Path | None = None
    legacy_dir: Path = field(default_factory=default_legacy_dir)
    expected_versions: dict[str, str] = field(default_factory=lambda: dict(BASELINE_VERSIONS))

    def resolved_work_dir(self) -> Path:
        return self.work_dir or self.out_prefix.parent / f"{self.out_prefix.name}.legacy_work"


def prepare_script(run: LegacyRun, work_dir: Path) -> tuple[Path, str | None]:
    """Copy the verified script into work_dir and patch the copy if instrumented."""
    source = verify_script(run.legacy_dir, run.script)
    target = work_dir / "targetAsm.pl"
    shutil.copyfile(source, target)
    target.chmod(0o644)
    if not run.instrumented:
        return target, None
    patch_file = run.legacy_dir / PATCH
    require_tool("patch")
    proc = subprocess.run(
        ["patch", "--no-backup-if-mismatch", "-p1", "-d", str(work_dir), "-i", str(patch_file)],
        capture_output=True,
        text=True,
        check=False,
    )
    if proc.returncode != 0:
        raise ToolError(f"Instrumentation patch did not apply:\n{proc.stdout}{proc.stderr}")
    return target, sha256_file(patch_file)


def parse_gnu_time(path: Path) -> dict[str, float]:
    """Wall time, CPU time and peak RSS from `/usr/bin/time -v` output."""
    text = path.read_text() if path.exists() else ""
    values: dict[str, float] = {}
    if m := re.search(r"Maximum resident set size \(kbytes\): (\d+)", text):
        values["peak_rss_kb"] = float(m.group(1))
    user = re.search(r"User time \(seconds\): ([\d.]+)", text)
    system = re.search(r"System time \(seconds\): ([\d.]+)", text)
    if user and system:
        values["cpu_seconds"] = float(user.group(1)) + float(system.group(1))
    return values


def file_record(path: Path) -> dict[str, Any]:
    return {"path": str(path), "bytes": path.stat().st_size, "sha256": sha256_file(path)}


def run_legacy(run: LegacyRun) -> dict[str, Any]:
    """Execute one legacy run; return the manifest (also written next to the outputs)."""
    env_prefix = run.env_prefix.resolve()
    tools = resolve_toolset(env_prefix, run.expected_versions)
    db = run.db.resolve()
    reads = [r.resolve() for r in run.reads]
    for path in [db, *reads]:
        if not path.is_file():
            raise InputError(f"Input file not found: {path}")
    if run.iterations == 0 or run.threads < 1:
        raise InputError("iterations must be non-zero (-1 = unlimited) and threads >= 1")
    if run.script == "human_microbiome_fixed_rounds" and run.iterations < 1:
        raise InputError("human_microbiome_fixed_rounds needs iterations >= 1 (it has no saturation stop)")

    work_dir = run.resolved_work_dir().resolve()
    if work_dir.exists():
        raise InputError(f"Work directory {work_dir} already exists; choose a new one")
    work_dir.mkdir(parents=True)
    run.out_prefix.parent.mkdir(parents=True, exist_ok=True)

    script, patch_sha = prepare_script(run, work_dir)
    output = work_dir / "out"
    cmd = build_command(tools["perl"]["path"], script, run.iterations, run.threads, output, db, reads)
    log_path = work_dir / "targetAsm.log"
    time_path = work_dir / "time.txt"
    wrapped = [str(GNU_TIME), "-v", "-o", str(time_path), *cmd] if GNU_TIME.exists() else cmd

    started = dt.datetime.now(dt.UTC)
    t0 = time.perf_counter()
    with log_path.open("w") as log:
        # The script calls kma and spades.py by name: put the chosen environment first.
        env = {**os.environ, "PATH": f"{env_prefix / 'bin'}{os.pathsep}{os.environ.get('PATH', '')}"}
        proc = subprocess.run(wrapped, cwd=work_dir, env=env, stdout=log, stderr=subprocess.STDOUT, check=False)
    wall = time.perf_counter() - t0

    log_text = log_path.read_text()
    reported = re.search(r"Total number of iterations:\s+(\d+)", log_text)
    outputs: dict[str, Any] = {}
    for suffix in OUTPUT_SUFFIXES:
        produced = Path(f"{output}{suffix}")
        if produced.exists():
            dest = Path(f"{run.out_prefix}{suffix}")
            shutil.copyfile(produced, dest)
            outputs[suffix] = file_record(dest)
        else:
            outputs[suffix] = None

    rounds_path = None
    n_snapshots = None
    if run.instrumented:
        rows = parse_trace(Path(f"{output}.iters"))
        rounds_path = Path(f"{run.out_prefix}.rounds.tsv")
        write_rounds_tsv(rows, rounds_path)
        n_snapshots = len(rows)

    manifest: dict[str, Any] = {
        "schema": MANIFEST_SCHEMA,
        "argextender_version": __version__,
        "kind": "legacy_run",
        "started_utc": started.isoformat(),
        "exit_code": proc.returncode,
        "command": cmd,
        "work_dir": str(work_dir),
        "log": str(log_path),
        "script": {
            "name": run.script,
            "role": "vendored baseline" if run.script in SCRIPTS else "corrected comparator (not the baseline)",
            "vendored_path": str(run.legacy_dir / ALL_SCRIPTS[run.script]),
            "sha256": sha256_file(run.legacy_dir / ALL_SCRIPTS[run.script]),
            "instrumented": run.instrumented,
            "patch_sha256": patch_sha,
        },
        "parameters": {"iterations": run.iterations, "threads": run.threads},
        "inputs": {"db": file_record(db), "reads": [file_record(r) for r in reads]},
        "environment": {"prefix": str(env_prefix), "expected_versions": run.expected_versions},
        "tools": tools,
        "platform": {"machine": platform.machine(), "system": platform.platform(), "python": platform.python_version()},
        "host": host_info(),
        "slurm": slurm_info(),
        "source": git_info(),
        "resources": {"wall_seconds": round(wall, 3), **parse_gnu_time(time_path)},
        "legacy_reported_iterations": int(reported.group(1)) if reported else None,
        "iterations_run": n_snapshots,
        "outputs": outputs,
        "rounds_tsv": str(rounds_path) if rounds_path else None,
    }
    manifest_path = Path(f"{run.out_prefix}.run_manifest.json")
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n")
    if proc.returncode != 0:
        raise ToolError(f"targetAsm.pl exited with code {proc.returncode}; see {log_path}")
    return manifest
