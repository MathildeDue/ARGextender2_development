"""The legacy scaffold selection's matchAsm (`argextender.recruit.kma.match_asm`) equals targetAsm.pl's.

The Perl `matchAsm` is taken read-only from the vendored script and run with perl on the same `.frag.gz`
as the Python selection, so the selection logic is compared with the original itself. (The retired
`legacy-match` graph-anchor rule, D50, applied the same selection to graph segments; its end-to-end test
was removed with the rule, D56.)
"""

from __future__ import annotations

import gzip
import re
import shutil
import subprocess
from pathlib import Path

import pytest

from argextender.recruit.kma import match_asm

LEGACY = Path(__file__).resolve().parents[1] / "legacy"


def perl_match_asm(script: Path, frag: Path, out: Path) -> list[tuple[str, str]]:
    """Run the original matchAsm sub (extracted unchanged) on `frag`; return its (name, sequence) records."""
    src = script.read_text()
    sub = re.search(r"^sub matchAsm \{.*?^\}", src, re.S | re.M)
    assert sub is not None
    harness = out.parent / "match_asm.pl"
    harness.write_text("use strict;\nuse warnings;\n" + sub.group(0) + "\n&matchAsm($ARGV[0], $ARGV[1]);\n")
    subprocess.run([shutil.which("perl") or "perl", str(harness), str(frag), str(out)], check=True)
    lines = out.read_text().splitlines()
    return [(lines[i][1:], lines[i + 1]) for i in range(0, len(lines), 2)]


FRAG_CASES = {
    # one query, several templates (-a), lines adjacent
    "multi_template": [("ACGT", "seg_1", "pan_27"), ("ACGT", "seg_1", "pan_81")],
    # the same query again after another one (uniq only removes adjacent duplicates; the hash keeps the first)
    "non_adjacent_repeat": [("ACGT", "s1", "pan_1"), ("GGCC", "s2", "pan_1"), ("ACGT", "s1", "pan_2")],
    # the same name with a different sequence column (reverse-complemented query): the first line wins
    "same_name_other_seq": [("AACC", "7", "pan_27"), ("GGTT", "7", "pan_27")],
    "many": [(f"{'ACGT' * (i + 1)}", str(i), f"pan_{i % 3}") for i in range(25)],
    "empty": [],
}


@pytest.mark.parametrize("script", ["original/targetAsm.pl", "human_microbiome/targetAsm.pl"])
@pytest.mark.parametrize("case", sorted(FRAG_CASES))
def test_python_selection_equals_perl_match_asm(tmp_path: Path, script: str, case: str) -> None:
    frag = tmp_path / "x.frag.gz"
    with gzip.open(frag, "wt") as h:
        for seq, query, template in FRAG_CASES[case]:
            h.write(f"{seq}\t1\t100\t0\t{len(seq)}\t{template}\t{query}\n")
    assert match_asm(frag) == perl_match_asm(LEGACY / script, frag, tmp_path / "perl.fasta")
