"""Run the vendored human-microbiome targetAsm.pl on fixture #1 (M1 acceptance).

The baseline environment is named explicitly by ARGEXTENDER_LEGACY_ENV (the
argextender-baseline prefix: perl, KMA 1.4.9, SPAdes 3.15.5). The KMA-version
control additionally needs ARGEXTENDER_DEV_ENV (argextender-dev with KMA
1.6.18 and SPAdes 3.15.5). Tests are skipped when an environment is missing.
"""

from __future__ import annotations

import gzip
import json
import os
from pathlib import Path
from typing import Any

import pytest
from conftest import FIXTURES
from make_fixture import DB_SUBSET, read_fasta, revcomp

from argextender.errors import ToolError
from argextender.legacy.harness import BASELINE_VERSIONS, LEGACY_TOOLS, OUTPUT_SUFFIXES, LegacyRun, run_legacy

DEV_VERSIONS = {"kma": "1.6.18", "spades.py": "3.15.5"}
ITERATIONS = 2  # legacy iter: at most 1 + 2 iterations, keeps the suite short
DATA = FIXTURES / "data" / "fixture1"
READS = [DATA / "reads_1.fastq", DATA / "reads_2.fastq", DATA / "reads_singleton.fastq"]


def env_from(var: str) -> Path | None:
    value = os.environ.get(var)
    if not value:
        return None
    prefix = Path(value)
    return prefix if all((prefix / "bin" / tool).exists() for tool in LEGACY_TOOLS) else None


BASELINE_ENV = env_from("ARGEXTENDER_LEGACY_ENV")
DEV_ENV = env_from("ARGEXTENDER_DEV_ENV")

pytestmark = [
    pytest.mark.integration,
    pytest.mark.skipif(
        BASELINE_ENV is None,
        reason="set ARGEXTENDER_LEGACY_ENV to an argextender-baseline prefix with perl, kma 1.4.9 and spades.py "
        "3.15.5 (SPAdes 3.15.5 is not available on linux-aarch64)",
    ),
]


def content(path: Path) -> bytes:
    return gzip.decompress(path.read_bytes()) if path.suffix == ".gz" else path.read_bytes()


@pytest.fixture(scope="module")
def runs(tmp_path_factory: pytest.TempPathFactory) -> dict[str, tuple[Path, dict[str, Any]]]:
    assert BASELINE_ENV is not None
    root = tmp_path_factory.mktemp("legacy")
    results = {}
    for name, instrumented in (("plain", False), ("instrumented", True)):
        prefix = root / name / "fixture1"
        run = LegacyRun("human_microbiome", ITERATIONS, 1, DB_SUBSET, READS, prefix, BASELINE_ENV, instrumented)
        results[name] = (prefix, run_legacy(run))
    return results


def test_four_outputs_and_arg_recovered(runs: dict[str, tuple[Path, dict[str, Any]]]) -> None:
    prefix, manifest = runs["plain"]
    for suffix in OUTPUT_SUFFIXES:
        assert Path(f"{prefix}{suffix}").exists(), suffix
    arg = read_fasta(DB_SUBSET)["pan_27"]
    contigs = read_fasta(Path(f"{prefix}.fasta")).values()
    assert any(arg in c or revcomp(arg) in c for c in contigs)
    assert manifest["exit_code"] == 0


def test_instrumented_outputs_identical(runs: dict[str, tuple[Path, dict[str, Any]]]) -> None:
    plain, _ = runs["plain"]
    instrumented, _ = runs["instrumented"]
    for suffix in OUTPUT_SUFFIXES:
        assert content(Path(f"{plain}{suffix}")) == content(Path(f"{instrumented}{suffix}")), suffix


def test_manifest_and_rounds(runs: dict[str, tuple[Path, dict[str, Any]]]) -> None:
    assert BASELINE_ENV is not None
    prefix, manifest = runs["instrumented"]
    on_disk = json.loads(Path(f"{prefix}.run_manifest.json").read_text())
    assert on_disk == manifest
    assert manifest["tools"]["kma"]["version"] == BASELINE_VERSIONS["kma"]
    assert manifest["tools"]["spades.py"]["version"] == BASELINE_VERSIONS["spades.py"]
    assert manifest["environment"]["prefix"] == str(BASELINE_ENV.resolve())
    assert manifest["inputs"]["db"]["sha256"] and manifest["script"]["sha256"]
    assert manifest["resources"]["wall_seconds"] > 0
    assert "peak_rss_kb" in manifest["resources"]
    assert manifest["host"]["hostname"] and manifest["host"]["cpu_model"]
    assert manifest["source"] is not None and len(manifest["source"]["commit"]) == 40
    if os.environ.get("SLURM_JOB_ID"):
        assert manifest["slurm"]["job_id"] == os.environ["SLURM_JOB_ID"]
    rows = Path(f"{prefix}.rounds.tsv").read_text().splitlines()[1:]
    # one row per runIteration call: the first call plus the loop iterations the script reports
    assert len(rows) == manifest["legacy_reported_iterations"] + 1 == manifest["iterations_run"]


def test_empty_singletons_file_fails_in_first_recruitment(tmp_path: Path) -> None:
    """Confirmed legacy behaviour (M1, job 179676): with KMA 1.4.9 an empty singletons file stops the run.

    KMA cannot determine the format of the 0-byte FASTQ and exits non-zero in
    the first recruitment call (`-mem_mode -1t1 ...`); targetAsm.pl dies with
    "Failed command" before any assembly, so no output is written. The
    baseline is run as-is: the harness neither drops the empty file nor
    changes the invocation.
    """
    assert BASELINE_ENV is not None
    empty = DATA / "reads_singleton_empty.fastq"
    assert empty.stat().st_size == 0
    reads = [DATA / "reads_1.fastq", DATA / "reads_2.fastq", empty]
    prefix = tmp_path / "empty_s"
    with pytest.raises(ToolError, match="targetAsm.pl exited with code"):
        run_legacy(LegacyRun("human_microbiome", 1, 1, DB_SUBSET, reads, prefix, BASELINE_ENV))

    manifest = json.loads(Path(f"{prefix}.run_manifest.json").read_text())
    assert manifest["exit_code"] != 0
    assert manifest["tools"]["kma"]["version"] == BASELINE_VERSIONS["kma"]
    assert all(record is None for record in manifest["outputs"].values())

    log = Path(manifest["log"]).read_text()
    assert f"Cannot determine format of file:\t{empty.resolve()}" in log
    failed = [line for line in log.splitlines() if line.startswith("Failed command:")]
    assert len(failed) == 1
    # the stage: the first recruitment run (reads -> seed targets), which reads the empty file
    assert "kma -i " in failed[0] and str(empty.resolve()) in failed[0] and "-mem_mode -1t1" in failed[0]
    assert log.count("Running cmd:\tkma -i ") == 1
    assert "spades.py" not in log  # no assembly was attempted


@pytest.mark.skipif(DEV_ENV is None, reason="set ARGEXTENDER_DEV_ENV to argextender-dev with spades.py 3.15.5")
def test_kma_version_control(runs: dict[str, tuple[Path, dict[str, Any]]], tmp_path: Path) -> None:
    """Perl with KMA 1.6.18 on the same inputs as the KMA 1.4.9 baseline (plan §10.5, control 5).

    Output differences are a finding to report, not a failure; the test checks
    that the control runs and is recorded with the intended versions.
    """
    assert DEV_ENV is not None
    run = LegacyRun(
        "human_microbiome",
        ITERATIONS,
        1,
        DB_SUBSET,
        READS,
        tmp_path / "kma1618",
        DEV_ENV,
        instrumented=True,
        expected_versions=dict(DEV_VERSIONS),
    )
    manifest = run_legacy(run)
    assert manifest["tools"]["kma"]["version"] == DEV_VERSIONS["kma"]
    assert runs["instrumented"][1]["tools"]["kma"]["version"] == BASELINE_VERSIONS["kma"]
