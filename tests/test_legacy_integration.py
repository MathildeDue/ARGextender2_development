"""Run the vendored human-microbiome targetAsm.pl on fixture #1 (M1 acceptance).

Needs perl, kma (1.4.9) and spades.py (3.15.5) on PATH; skipped otherwise.
"""

from __future__ import annotations

import gzip
import json
import shutil
from pathlib import Path

import pytest
from make_fixture import DB_SUBSET, read_fasta, revcomp

from argextender.legacy.harness import OUTPUT_SUFFIXES, LegacyRun, run_legacy

pytestmark = [
    pytest.mark.integration,
    pytest.mark.skipif(
        not all(shutil.which(t) for t in ("perl", "kma", "spades.py")),
        reason="needs perl, kma and spades.py on PATH (SPAdes 3.15.5 is not available on linux-aarch64)",
    ),
]

ITERATIONS = 2  # legacy iter: at most 1 + 2 iterations, keeps the suite short


def content(path: Path) -> bytes:
    return gzip.decompress(path.read_bytes()) if path.suffix == ".gz" else path.read_bytes()


@pytest.fixture(scope="module")
def runs(tmp_path_factory: pytest.TempPathFactory) -> dict[str, tuple[Path, dict]]:
    from conftest import FIXTURES

    data = FIXTURES / "data" / "fixture1"
    reads = [data / "reads_1.fastq", data / "reads_2.fastq", data / "reads_singleton.fastq"]
    root = tmp_path_factory.mktemp("legacy")
    results = {}
    for name, instrumented in (("plain", False), ("instrumented", True)):
        prefix = root / name / "fixture1"
        manifest = run_legacy(LegacyRun("human_microbiome", ITERATIONS, 1, DB_SUBSET, reads, prefix, instrumented))
        results[name] = (prefix, manifest)
    return results


def test_four_outputs_and_arg_recovered(runs: dict[str, tuple[Path, dict]]) -> None:
    prefix, manifest = runs["plain"]
    for suffix in OUTPUT_SUFFIXES:
        assert Path(f"{prefix}{suffix}").exists(), suffix
    arg = read_fasta(DB_SUBSET)["pan_27"]
    contigs = read_fasta(Path(f"{prefix}.fasta")).values()
    assert any(arg in c or revcomp(arg) in c for c in contigs)
    assert manifest["exit_code"] == 0


def test_instrumented_outputs_identical(runs: dict[str, tuple[Path, dict]]) -> None:
    plain, _ = runs["plain"]
    instrumented, _ = runs["instrumented"]
    for suffix in OUTPUT_SUFFIXES:
        assert content(Path(f"{plain}{suffix}")) == content(Path(f"{instrumented}{suffix}")), suffix


def test_manifest_and_rounds(runs: dict[str, tuple[Path, dict]]) -> None:
    prefix, manifest = runs["instrumented"]
    on_disk = json.loads(Path(f"{prefix}.run_manifest.json").read_text())
    assert on_disk == manifest
    assert "KMA-1.4.9" in manifest["tools"]["kma"]
    assert "3.15.5" in manifest["tools"]["spades.py"]
    assert manifest["inputs"]["db"]["sha256"] and manifest["script"]["sha256"]
    assert manifest["resources"]["wall_seconds"] > 0
    assert "peak_rss_kb" in manifest["resources"]
    rows = Path(f"{prefix}.rounds.tsv").read_text().splitlines()[1:]
    # one row per runIteration call: the first call plus the loop iterations the script reports
    assert len(rows) == manifest["legacy_reported_iterations"] + 1 == manifest["iterations_run"]


def test_empty_singletons_file(tmp_path: Path) -> None:
    from conftest import FIXTURES

    data = FIXTURES / "data" / "fixture1"
    reads = [data / "reads_1.fastq", data / "reads_2.fastq", data / "reads_singleton_empty.fastq"]
    manifest = run_legacy(LegacyRun("human_microbiome", 1, 1, DB_SUBSET, reads, tmp_path / "empty_s"))
    assert manifest["exit_code"] == 0
