"""Experimental recruitment options: the round targets' k-mer size (kma index -k) and no read alignment (-sasm).

With the stand-in KMA (it logs every call): the options change only the round targets' index and the
recruitment call; the selection database keeps the legacy index flags; defaults are unchanged.
"""

from __future__ import annotations

from typing import Any

import pytest
from test_msg_workflow import cfg, env  # noqa: F401  (env is a fixture)

from argextender.orchestrator import run_workflow

C7 = {"profile": "compat", "target_source": "scaffolds", "schedule": "C", "stop_rule": "fixed-rounds"}


def calls(e: dict[str, Any]) -> list[str]:
    return (e["tmp"] / "calls.txt").read_text().splitlines()


def test_kmer_size_and_skip_alignment_reach_only_the_recruitment(env: dict[str, Any]) -> None:  # noqa: F811
    c = cfg(env, "sasm", **C7, max_loop_rounds=3, recruit_kmer_size=25, recruit_skip_alignment=True)
    m = run_workflow(c)
    assert m["config"]["recruit_kmer_size"] == 25 and m["config"]["recruit_skip_alignment"] is True
    log = calls(env)
    targets = [x for x in log if x.startswith("index") and "target_db" in x]
    selection = [x for x in log if x.startswith("index") and "selection" in x]
    recruit = [x for x in log if "-mem_mode" in x]
    assert len(targets) == len(recruit) == 4 and all(x.endswith(" -k 25") for x in targets)
    assert selection and all(x.endswith(" -m 14") for x in selection)
    assert all(" -sasm" in x and " -mrc 0.25 " in x for x in recruit)
    assert not any("-sasm" in x for x in log if "-mem_mode" not in x)  # no other call changes


def test_skip_alignment_alone_keeps_the_production_index(env: dict[str, Any]) -> None:  # noqa: F811
    run_workflow(cfg(env, "sasm_k16", **C7, max_loop_rounds=2, recruit_skip_alignment=True))
    log = calls(env)
    assert all(x.endswith(" -m 14") for x in log if x.startswith("index"))
    assert all(" -sasm" in x for x in log if "-mem_mode" in x)


def test_defaults_keep_the_legacy_recruitment(env: dict[str, Any]) -> None:  # noqa: F811
    run_workflow(cfg(env, "default", **C7, max_loop_rounds=2))
    log = calls(env)
    assert all(x.endswith(" -m 14") for x in log if x.startswith("index"))
    assert not any("-sasm" in x for x in log)


@pytest.mark.parametrize(
    ("kw", "message"),
    [
        ({"recruit_kmer_size": 12}, "between 16 and 31"),
        ({"recruit_kmer_size": 33}, "between 16 and 31"),
        ({"recruit_skip_alignment": True, "stop_rule": "legacy-corrected"}, "fixed-rounds"),
    ],
)
def test_recruitment_options_are_checked(env: dict[str, Any], kw: dict[str, Any], message: str) -> None:  # noqa: F811
    with pytest.raises(ValueError, match=message):
        cfg(env, **{**C7, **kw})
