"""slurm/kma_sasm_test.py on a saved round built from the F1 fixture, with the real KMA 1.6.18 and minimap2.

The round's recruitment is first made with the production flags (the run's own recruitment, the
baseline); every variant's reads and the baseline's are placed and labelled with the CAMI categories.
"""

from __future__ import annotations

import csv
import gzip
import json
import subprocess
import sys
from pathlib import Path

import pytest
from suite import make_scenario
from test_abc_compare import CLUSTERS, MINIMAP2, SC, cami_truth

from argextender.eval.legacy_score import read_clusters
from argextender.readstore import StreamStore
from argextender.recruit.kma import INDEX_FLAGS, RECRUIT_FLAGS

KMA = Path(__file__).resolve().parents[2] / "ARGprofiler2-envs" / "argextender-dev" / "bin" / "kma"


@pytest.mark.skipif(not (KMA.is_file() and MINIMAP2.is_file()), reason="pinned KMA or minimap2 not installed")
def test_kma_sasm_test_script(tmp_path: Path) -> None:
    from make_fixture import read_fasta

    fx = make_scenario(SC, tmp_path / "fx")
    work = tmp_path / "A-graph" / SC / "x.argx_work"
    rd = work / "round_001"
    rd.mkdir(parents=True)
    r1, r2, rs = fx / "reads_1.fastq", fx / "reads_2.fastq", fx / "reads_singleton.fastq"
    StreamStore.prepare(r1, r2, rs, work / "reads")
    (work / "checkpoint.json").write_text(
        json.dumps({"config": {"reads_1": str(r1), "reads_2": str(r2), "singletons": str(rs)}})
    )
    gene = read_fasta(Path(__file__).parent / "fixtures" / "data" / "panres2_filtered_subset_m2.fasta")["pan_27"]
    (work / "seeds.fasta").write_text(f">pan_27\n{gene}\n")
    (rd / "target.fasta").write_text(f">pan_27\n{gene}\n")
    reads = [str(work / "reads" / f"reads_internal_{m}.fastq") for m in ("1", "2", "s")]
    subprocess.run(
        [str(KMA), "index", "-i", str(rd / "target.fasta"), "-o", str(rd / "target_db"), *INDEX_FLAGS],
        check=True,
        capture_output=True,
    )
    subprocess.run(
        [
            str(KMA),
            "-i",
            *reads,
            "-o",
            str(rd / "recruit"),
            "-tmp",
            "-t_db",
            str(rd / "target_db"),
            *RECRUIT_FLAGS,
            "-t",
            "1",
        ],
        check=True,
        capture_output=True,
        cwd=rd,
    )
    truth_root = tmp_path / "truth_root"
    truth_root.mkdir()
    (truth_root / SC).symlink_to(cami_truth(fx, tmp_path / "t"))
    meta = tmp_path / "PanGenes.tsv"
    meta.write_text(
        "PanGene\tmember_of_PanGeneCluster\n" + "".join(f"{g}\t{c}\n" for g, c in read_clusters(CLUSTERS).items())
    )
    out = tmp_path / "out"
    script = Path(__file__).resolve().parents[1] / "slurm" / "kma_sasm_test.py"
    args = [
        sys.executable,
        str(script),
        "--case",
        f"{work}:1",
        "--k",
        "25,31",
        "--kma",
        str(KMA),
        "--minimap2",
        str(MINIMAP2),
    ]
    args += ["--truth-root", str(truth_root), "--panres-meta", str(meta), "--threads", "2", "--out", str(out)]
    res = subprocess.run(args, capture_output=True, text=True)
    assert res.returncode == 0, res.stderr[-3000:]
    assert "1 cases, 2 KMA runs without alignment" in res.stdout
    rows = {r["variant"]: r for r in csv.DictReader((out / "variants.tsv").open(), delimiter="\t")}
    assert list(rows) == ["run", "sasm-k25", "sasm-k31"]
    assert int(rows["run"]["recruited"]) > 100 and rows["run"]["kma_cpu_s"] == ""
    for name in ("sasm-k25", "sasm-k31"):
        r = rows[name]
        assert r["index_exit"] == "0" and r["kma_exit"] == "0" and float(r["kma_cpu_s"]) >= 0
        assert r["frag_written"] == "1" and int(r["shared_with_run"]) > 0
    for r in rows.values():
        if r["frag_written"] == "1":
            cats = sum(int(v) for k, v in r.items() if k.startswith("cat_"))
            assert cats == int(r["recruited"])
    assert "-sasm" in (out / "commands.tsv").read_text() and not (out / "work").exists()
    with gzip.open(next(out.glob("placements_*.paf.gz")), "rt") as h:
        assert h.readline()
