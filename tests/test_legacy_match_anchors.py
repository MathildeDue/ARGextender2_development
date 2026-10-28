"""Original-compatible graph anchors (`legacy-match`): targetAsm.pl's matchAsm applied to graph segments.

The Perl `matchAsm` is taken read-only from the vendored script and run with perl on the same `.frag.gz`
as the Python selection, so the selection logic is compared with the original itself.
"""

from __future__ import annotations

import gzip
import json
import re
import shutil
import subprocess
from pathlib import Path
from typing import Any

import pytest
from test_msg_workflow import cfg, env, records, targets_table  # noqa: F401  (env is a fixture)

from argextender.orchestrator import run_workflow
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


def test_legacy_match_mode_end_to_end(env: dict[str, Any]) -> None:  # noqa: F811
    legacy = cfg(env, "legacy", graph_anchor_rule="legacy-match")
    m = run_workflow(legacy)
    assert m["config"]["graph_anchor_rule"] == "legacy-match" and m["target_fallbacks"] == []
    r0 = legacy.work_dir / "round_000"
    prov = json.loads((r0 / "targets_provenance.json").read_text())
    assert prov["anchor_rule"] == "legacy-match" and "candidate_only" not in prov
    # the stand-in KMA selection reports the first segment (the ARG segment "2") against pan_27
    assert [x["segment"] for x in prov["legacy_match"]] == ["2"] and prov["legacy_match"][0]["template"] == "pan_27"
    assert (r0 / "graph_select.frag.gz").is_file() and not (r0 / "graph_vs_seeds.sam").exists()
    # the selection command is exactly targetAsm.pl's (-ID 50 -na -nc -a -proxi -0.7)
    calls = Path(env["tmp"] / "calls.txt").read_text().splitlines()
    sel = [c for c in calls if "graph_select" in c][0]
    assert " -ID 50 -na -nc -a -proxi -0.7 " in f" {sel} " and "-sam" not in sel and "-mrs" not in sel
    # whole component, one reference per segment, as with the D49 rule
    assert records(r0 / "next_targets.fasta")[0] == "seg_2_arg"
    assert targets_table(legacy.out_prefix)[0]["policy"] == "component"
