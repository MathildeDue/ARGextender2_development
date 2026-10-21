from __future__ import annotations

import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
FIXTURES = REPO / "tests" / "fixtures"
sys.path.insert(0, str(FIXTURES))


@pytest.fixture
def legacy_dir() -> Path:
    return REPO / "legacy"


@pytest.fixture
def fixture1() -> dict[str, Path]:
    data = FIXTURES / "data" / "fixture1"
    return {
        "db": FIXTURES / "data" / "panres2_filtered_subset20.fasta",
        "reference": data / "reference.fasta",
        "read_1": data / "reads_1.fastq",
        "read_2": data / "reads_2.fastq",
        "singletons": data / "reads_singleton.fastq",
        "singletons_empty": data / "reads_singleton_empty.fastq",
        "truth": data / "truth.tsv",
    }
