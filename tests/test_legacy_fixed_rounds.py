"""The fixed-rounds Perl comparator (legacy/corrected/targetAsm_fixed_rounds.pl) against the vendored script.

The vendored human-microbiome targetAsm.pl with one line commented out: the "no improvement" branch no
longer sets $reAsm = 0, so the loop is a plain countdown of `iter` iterations after the first round
(1 + iter recruitment/assembly rounds), whatever the summed readCountAln does. Real Perl, fake KMA and
SPAdes (helpers shared with test_legacy_stopfix.py).
"""

from __future__ import annotations

import shutil
import subprocess
from pathlib import Path

import pytest
from test_legacy_stopfix import MAX_RECRUITMENTS, STALL, command_log, content, fake_env, needs_perl, run

from argextender.errors import InputError
from argextender.legacy.harness import (
    COMPARATOR_CHECKSUMS,
    COMPARATORS,
    OUTPUT_SUFFIXES,
    PATCH,
    SCRIPTS,
    LegacyRun,
    read_checksums,
    run_legacy,
    verify_script,
)
from argextender.tools import sha256_file

NAME = "human_microbiome_fixed_rounds"
FIX = Path("patches/fixed_rounds.patch")


@needs_perl
def test_comparator_is_the_vendored_script_plus_the_one_line_patch(tmp_path: Path, legacy_dir: Path) -> None:
    shutil.copyfile(legacy_dir / SCRIPTS["human_microbiome"], tmp_path / "targetAsm.pl")
    subprocess.run(["patch", "-p1", "-d", str(tmp_path), "-i", str(legacy_dir / FIX)], check=True, capture_output=True)
    assert (tmp_path / "targetAsm.pl").read_bytes() == (legacy_dir / COMPARATORS[NAME]).read_bytes()
    body = [line for line in (legacy_dir / FIX).read_text().splitlines() if not line.startswith(("---", "+++"))]
    assert [line for line in body if line.startswith("-")] == ["-\t\t\t$reAsm = 0;"]
    assert [line for line in body if line.startswith("+")] == [
        "+\t\t\t# $reAsm = 0;  # fixed rounds: no saturation stop"
    ]


def test_comparator_checksum_and_vendored_scripts_untouched(legacy_dir: Path) -> None:
    path = verify_script(legacy_dir, NAME)
    assert sha256_file(path) == read_checksums(legacy_dir, COMPARATOR_CHECKSUMS)[COMPARATORS[NAME].as_posix()]
    assert (
        sha256_file(verify_script(legacy_dir, "human_microbiome"))
        == read_checksums(legacy_dir)[SCRIPTS["human_microbiome"].as_posix()]
    )
    assert NAME not in SCRIPTS  # never listed as a vendored baseline


@needs_perl
def test_instrumentation_patch_applies_to_the_comparator(tmp_path: Path, legacy_dir: Path) -> None:
    shutil.copyfile(legacy_dir / COMPARATORS[NAME], tmp_path / "targetAsm.pl")
    (tmp_path / "targetAsm.pl").chmod(0o644)
    subprocess.run(
        ["patch", "-p1", "-d", str(tmp_path), "-i", str(legacy_dir / PATCH)], check=True, capture_output=True
    )
    subprocess.run(["perl", "-c", str(tmp_path / "targetAsm.pl")], check=True, capture_output=True)


@needs_perl
@pytest.mark.parametrize(
    "counts",
    [
        STALL,  # plateau at loop iteration 2: the vendored script never stops, the stop fix stops there
        [5, 0],  # nothing recruited in loop iteration 1
        [1, 2, 3, 2, 5],  # a drop
        list(range(1, 100)),  # always increasing
    ],
)
@pytest.mark.parametrize("iterations", [1, 5, 14])
def test_exactly_one_plus_iter_rounds(
    tmp_path: Path,
    fixture1: dict[str, Path],
    monkeypatch: pytest.MonkeyPatch,
    counts: list[int],
    iterations: int,
) -> None:
    manifest, prefix, calls = run(tmp_path, fixture1, monkeypatch, NAME, counts, iterations)
    assert iterations + 1 < MAX_RECRUITMENTS
    assert manifest is not None and manifest["exit_code"] == 0
    assert calls == iterations + 1
    assert manifest["legacy_reported_iterations"] == iterations
    assert manifest["script"]["role"].startswith("corrected comparator")
    assert all(manifest["outputs"][s] is not None for s in OUTPUT_SUFFIXES)


@needs_perl
def test_identical_to_the_vendored_script_when_every_round_improves(
    tmp_path: Path, fixture1: dict[str, Path], monkeypatch: pytest.MonkeyPatch
) -> None:
    results = {}
    for script in ("human_microbiome", NAME):
        monkeypatch.chdir(tmp_path)
        sub = tmp_path / script
        sub.mkdir()
        manifest, prefix, calls = run(sub, fixture1, monkeypatch, script, list(range(1, 100)), 14)
        assert manifest is not None and manifest["exit_code"] == 0
        outputs = {s: content(Path(f"{prefix}{s}")) for s in OUTPUT_SUFFIXES}
        results[script] = (calls, manifest["legacy_reported_iterations"], outputs, command_log(prefix))
    assert results["human_microbiome"] == results[NAME]


@needs_perl
def test_unlimited_iterations_rejected(tmp_path: Path, fixture1: dict[str, Path]) -> None:
    reads = [fixture1["read_1"], fixture1["read_2"], fixture1["singletons"]]
    legacy = LegacyRun(NAME, -1, 1, fixture1["db"], reads, tmp_path / "out" / "fx", fake_env(tmp_path / "env"), False)
    with pytest.raises(InputError, match="iterations >= 1"):
        run_legacy(legacy)
