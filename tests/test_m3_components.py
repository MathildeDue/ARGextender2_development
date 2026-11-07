"""M3 components against the legacy algorithm: KMA output parsing, mate rescue, commands, inputs, stopping.

Parsers are checked on real KMA 1.6.18 output (tests/fixtures/data/kma_1.6.18_F5_round0)
against what targetAsm.pl derived from the same files. Mate rescue is checked
against a re-implementation of targetAsm.pl's name-based extractFastqById.
"""

from __future__ import annotations

import gzip
import re
import shutil
from pathlib import Path

import pytest

from argextender.assemble.spades import LEGACY_SPADES_FLAGS, LegacySpades
from argextender.errors import InputError
from argextender.fastq import FastqRecord, load_reads, normalise_name, parse_internal_id, write_internal_copies
from argextender.legacy.harness import COMPARATORS, SCRIPTS
from argextender.recruit.kma import RECRUIT_FLAGS, SELECT_FLAGS, frag_query_names, match_asm, sum_read_count_aln
from argextender.stop import StopState, legacy_iter_to_limit

KMA_SAMPLE = Path(__file__).resolve().parent / "fixtures" / "data" / "kma_1.6.18_F5_round0"
FX1 = Path(__file__).resolve().parent / "fixtures" / "data" / "fixture1"


# --- KMA outputs (real KMA 1.6.18 files) ---------------------------------------------


def test_recruited_names_equal_targetasm_read_list() -> None:
    names = frag_query_names(KMA_SAMPLE / "recruit.tmp.target.kma.frag.gz")
    perl = set((KMA_SAMPLE / "recruit.tmp.target.reads").read_text().split())
    assert names == perl and len(names) == 424


def test_read_count_aln_equals_the_rounds_value() -> None:
    assert sum_read_count_aln(KMA_SAMPLE / "recruit.tmp.target.kma.mapstat") == 424


def test_match_asm_reproduces_the_selected_contigs_byte_for_byte(tmp_path: Path) -> None:
    from argextender.recruit.kma import write_selected

    selected = match_asm(KMA_SAMPLE / "select.tmp.target.kma.frag.gz")
    write_selected(selected, tmp_path / "selected.fasta")
    assert (tmp_path / "selected.fasta").read_bytes() == (KMA_SAMPLE / "select.tmp.target.index.fasta").read_bytes()
    scaffolds = (KMA_SAMPLE / "spades.scaffolds.fasta").read_text().split(">")[1:]
    scaffold = "".join(scaffolds[0].splitlines()[1:])
    # column 1 holds the whole scaffold in the orientation of the matched reference: here reverse-complemented,
    # so legacy selected targets (and the final .fasta) can be the reverse complement of the SPAdes scaffold
    assert selected[0][1] == scaffold.translate(str.maketrans("ACGT", "TGCA"))[::-1]


# --- commands: identical to targetAsm.pl's ---------------------------------------------


@pytest.mark.parametrize("script", ["human_microbiome", "human_microbiome_stopfix"])
def test_flags_are_the_legacy_ones(legacy_dir: Path, script: str) -> None:
    source = (legacy_dir / {**SCRIPTS, **COMPARATORS}[script]).read_text()
    assert "-o %s -tmp -t_db %s.target " + " ".join(RECRUIT_FLAGS) + " -t %s" in source
    assert "-o %s -tmp -t_db %s " + " ".join(SELECT_FLAGS) + " -t %s" in source
    assert "kma index -i %s -o %s -m 14" in source
    assert "spades.py " + " ".join(LEGACY_SPADES_FLAGS) + " -o %s -t %s " in source


def test_spades_input_choice_follows_targetasm(tmp_path: Path) -> None:
    def fq(name: str, content: str) -> Path:
        p = tmp_path / name
        p.write_text(content)
        return p

    rec = "@r\nACGT\n+\nIIII\n"
    s = LegacySpades("spades.py")
    cmd, mode = s.command(fq("a1", rec), fq("a2", rec), fq("as", rec), tmp_path / "o")
    assert (
        mode == "--meta"
        and cmd is not None
        and cmd[-6:] == ["-1", str(tmp_path / "a1"), "-2", str(tmp_path / "a2"), "-s", str(tmp_path / "as")]
    )
    assert s.command(fq("b1", rec), fq("b2", rec), fq("bs", ""), tmp_path / "o")[1] == "--meta"
    cmd, mode = s.command(fq("c1", ""), fq("c2", ""), fq("cs", rec), tmp_path / "o")
    assert mode == "--sc" and cmd is not None and cmd[-2:] == ["-s", str(tmp_path / "cs")]
    assert s.command(fq("d1", ""), fq("d2", ""), fq("ds", ""), tmp_path / "o") == (None, None)
    # schedule T: the previous round's contigs as trusted contigs, in either mode, before the reads
    trusted = tmp_path / "selected.fasta"
    cmd, mode = s.command(fq("e1", rec), fq("e2", rec), fq("es", ""), tmp_path / "o", trusted)
    assert mode == "--meta" and cmd is not None and cmd[-7:-4] == ["--trusted-contigs", str(trusted), "--meta"]
    cmd, mode = s.command(fq("f1", ""), fq("f2", ""), fq("fs", rec), tmp_path / "o", trusted)
    assert (
        mode == "--sc"
        and cmd is not None
        and cmd[-5:] == ["--trusted-contigs", str(trusted), "--sc", "-s", str(tmp_path / "fs")]
    )


# --- mate rescue vs targetAsm.pl's extractFastqById ------------------------------------


def perl_extract(wanted_ids: set[str], records: list[FastqRecord]) -> list[str]:
    """targetAsm.pl extractFastqById: keep a record if its first token, or that token without /1 /2, is wanted;
    the wanted set holds every recruited name and its normalised form."""
    wanted = set(wanted_ids) | {normalise_name(w) for w in wanted_ids}
    return [r.text() for r in records if r.name in wanted or normalise_name(r.name) in wanted]


def renamed(path: Path, style: str, tmp: Path) -> Path:
    """fixture #1 reads rewritten in another naming style (same sequences, same order)."""
    out = tmp / f"{style}_{path.name}"
    lines = path.read_text().splitlines()
    for i in range(0, len(lines), 4):
        name = lines[i][1:].split()[0]
        base, mate = (name[:-2], name[-1]) if re.search(r"/[12]$", name) else (name, "0")
        if style == "illumina":
            lines[i] = f"@{base} {mate}:N:0:ACGT" if mate != "0" else f"@{base} 1:N:0:ACGT"
        elif style == "sra":
            lines[i] = f"@{base} {i // 4} length=150"
    out.write_text("\n".join(lines) + "\n")
    return out


@pytest.mark.parametrize("style", ["slash", "illumina", "sra"])
def test_mate_rescue_matches_name_based_extraction(tmp_path: Path, style: str) -> None:
    files = [FX1 / "reads_1.fastq", FX1 / "reads_2.fastq", FX1 / "reads_singleton.fastq"]
    if style != "slash":
        files = [renamed(f, style, tmp_path) for f in files]
    reads = load_reads(*files)
    # a recruitment result: some R1-only, some R2-only, some both, some singletons (by record index)
    direct = {(i, "1") for i in range(0, 3000, 7)} | {(i, "2") for i in range(3, 3000, 11)} | {(5, "s"), (60, "s")}
    pairs = sorted({i for i, m in direct if m in "12"})
    singles = sorted(i for i, m in direct if m == "s")
    ours = (
        [reads.r1[i].text() for i in pairs],
        [reads.r2[i].text() for i in pairs],
        [reads.singletons[i].text() for i in singles],
    )
    names = {reads.files()[m][i].name for i, m in direct}  # what KMA would report with original names
    perl = (perl_extract(names, reads.r1), perl_extract(names, reads.r2), perl_extract(names, reads.singletons))
    assert ours == perl


def test_internal_ids_round_trip(tmp_path: Path) -> None:
    reads = load_reads(FX1 / "reads_1.fastq", FX1 / "reads_2.fastq", FX1 / "reads_singleton.fastq")
    copies = write_internal_copies(reads, tmp_path)
    for mate, path in copies.items():
        headers = [line[1:] for i, line in enumerate(path.read_text().splitlines()) if i % 4 == 0]
        assert [parse_internal_id(h) for h in headers] == [(i, mate) for i in range(len(headers))]
        seqs = [line for i, line in enumerate(path.read_text().splitlines()) if i % 4 == 1]
        assert seqs == [r.seq for r in reads.files()[mate]]


# --- input validation -------------------------------------------------------------------


def test_out_of_sync_pairs_are_rejected(tmp_path: Path) -> None:
    lines = (FX1 / "reads_2.fastq").read_text().splitlines()
    shifted = tmp_path / "r2.fastq"
    shifted.write_text("\n".join(lines[4:] + lines[:4]) + "\n")
    with pytest.raises(InputError, match="out of sync"):
        load_reads(FX1 / "reads_1.fastq", shifted)


def test_unequal_pair_counts_are_rejected(tmp_path: Path) -> None:
    short = tmp_path / "r2.fastq"
    short.write_text("\n".join((FX1 / "reads_2.fastq").read_text().splitlines()[:-4]) + "\n")
    with pytest.raises(InputError, match="records"):
        load_reads(FX1 / "reads_1.fastq", short)


def test_empty_singletons_and_gzip_are_accepted(tmp_path: Path) -> None:
    gz = tmp_path / "r1.fastq.gz"
    gz.write_bytes(gzip.compress((FX1 / "reads_1.fastq").read_bytes()))
    reads = load_reads(gz, FX1 / "reads_2.fastq", FX1 / "reads_singleton_empty.fastq")
    assert len(reads.r1) == 3000 and reads.singletons == []


def test_malformed_fastq_is_rejected(tmp_path: Path) -> None:
    bad = tmp_path / "bad.fastq"
    bad.write_text("@r1\nACGT\n+\nIII\n")
    with pytest.raises(InputError, match="quality"):
        load_reads(bad, bad)


# --- stopping (the corrected comparator's cases, tests/test_legacy_stopfix.py) -----------


@pytest.mark.parametrize(
    ("counts", "limit", "loop_rounds", "stopped_by"),
    [
        ([10, 20, 20], 25, 2, "no_improvement"),
        ([1, 2, 3, 4, 4], 25, 4, "no_improvement"),
        ([20, 20, 20], 25, 2, "no_improvement"),
        ([5, 0], 25, 1, "no_improvement"),
        ([1, 2, 3, 2, 5], 25, 3, "no_improvement"),
        (list(range(1, 100)), 1, 1, "max_rounds"),
        (list(range(1, 100)), 25, 25, "max_rounds"),
        ([10, 20, 20], None, 2, "no_improvement"),  # legacy iter < 0
    ],
)
def test_legacy_corrected_rule_matches_the_comparator(
    counts: list[int], limit: int | None, loop_rounds: int, stopped_by: str
) -> None:
    stop = StopState("legacy-corrected", limit)
    assert not stop.after_round_zero(targets_empty=False)
    r = 0
    while True:
        r += 1
        if stop.after_loop_round(r, counts[r], targets_empty=False):
            break
    assert (r, stop.stopped_by) == (loop_rounds, stopped_by)


def test_fixed_rounds_ignores_plateaus_and_empty_target_stops() -> None:
    stop = StopState("fixed-rounds", 3)
    assert [stop.after_loop_round(r, 5, False) for r in (1, 2, 3)] == [False, False, True]
    assert stop.stopped_by == "max_rounds"
    empty = StopState("legacy-corrected", 25)
    assert empty.after_round_zero(targets_empty=True) and empty.stopped_by == "empty_target"
    assert legacy_iter_to_limit(-1) is None and legacy_iter_to_limit(25) == 25


@pytest.mark.skipif(shutil.which("perl") is None, reason="needs perl")
@pytest.mark.parametrize("style", ["slash", "illumina", "sra"])
def test_mate_rescue_matches_the_perl_scripts_own_extraction(tmp_path: Path, legacy_dir: Path, style: str) -> None:
    """The exact extractFastqById sub of the Perl script, run on the same recruited names, gives the same files."""
    from argextender.legacy.perl_extract import extract_sub, perl_extract

    files = [FX1 / "reads_1.fastq", FX1 / "reads_2.fastq", FX1 / "reads_singleton.fastq"]
    if style != "slash":
        files = [renamed(f, style, tmp_path) for f in files]
    reads = load_reads(*files)
    direct = {(i, "1") for i in range(0, 3000, 13)} | {(i, "2") for i in range(4, 3000, 17)} | {(7, "s"), (90, "s")}
    ids = tmp_path / "ids.txt"
    ids.write_text("".join(sorted(f"{reads.files()[m][i].name}\n" for i, m in direct)))  # what the Perl run lists
    outs = [tmp_path / f"perl_{m}.fq" for m in ("1", "2", "s")]
    perl_extract(legacy_dir / COMPARATORS["human_microbiome_stopfix"], ids, list(zip(files, outs, strict=True)))
    pairs = sorted({i for i, m in direct if m in "12"})
    singles = sorted(i for i, m in direct if m == "s")
    ours = [
        "".join(r.text() for r in recs)
        for recs in ([reads.r1[i] for i in pairs], [reads.r2[i] for i in pairs], [reads.singletons[i] for i in singles])
    ]
    assert [o.read_text() for o in outs] == ours
    # the sub is the same in the vendored baseline and the comparator
    assert extract_sub(legacy_dir / SCRIPTS["human_microbiome"]) == extract_sub(
        legacy_dir / COMPARATORS["human_microbiome_stopfix"]
    )
