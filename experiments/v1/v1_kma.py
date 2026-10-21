"""V1: KMA read-template and short-segment feasibility (plan 02 §7.1).

Synthetic data only. Every KMA call uses the legacy recruitment command of
targetAsm.pl (`kma index -m 14`, then `-mem_mode -1t1 -mrc 0.25 -ID 50 -na -nc
-ef`), single-end style with R1 and R2 as separate inputs, as the original
does. Mate rescue is not applied: V1 measures what KMA itself recruits.

Experiments:
  E1  read templates: recall by overlap length, sequencing errors, flag variants
  E2  significance gate: one read template supported by 1-5 reads, database size
  E3  competing templates: near-identical template copies; paralogous regions
  E4  read headers and paired-end identifiers
  E5  short graph-segment-like templates (50-500 bp) vs one contig-like template
  E6  scaling: index and mapping time and memory for 10^3-10^6 read templates
  E7  internal mate-specific read identifiers: preserved by KMA, mapped back exactly (D45)

Usage: python v1_kma.py OUT_DIR [--kma PATH] [--only E1,E2,...] [--threads N]
"""

from __future__ import annotations

import argparse
import bisect
import csv
import gzip
import json
import random
import re
import subprocess
import time
from collections.abc import Iterable
from dataclasses import dataclass
from pathlib import Path
from typing import Any

READ_LEN = 150
INSERT_MEAN, INSERT_SD = 270, 20
COVERAGE = 30.0
REGION = (20_000, 23_000)  # the "pool" region whose reads become templates
E1_REGIONS = [(20_000 + 50_000 * i, 23_000 + 50_000 * i) for i in range(10)]  # 10 pool regions in 500 kb
LEGACY_FLAGS = ["-mem_mode", "-1t1", "-mrc", "0.25", "-ID", "50", "-na", "-nc", "-ef"]
OVERLAP_BINS = [0, 1, 20, 38, 50, 75, 150]  # bin edges (bp); 38 = 25% of a 150 bp read
ELIGIBLE_BP = 38
COMP = str.maketrans("ACGT", "TGCA")


def without(flags: list[str], flag: str, nargs: int = 0) -> list[str]:
    i = flags.index(flag)
    return flags[:i] + flags[i + 1 + nargs :]


VARIANTS = {
    "legacy": LEGACY_FLAGS,
    "no_ID": without(LEGACY_FLAGS, "-ID", 1),
    "no_1t1": without(LEGACY_FLAGS, "-1t1"),
    "no_gate": [*LEGACY_FLAGS, "-oa"],  # neither p-value nor relative-score test per template
}


# --- sequences and reads -------------------------------------------------------


def revcomp(seq: str) -> str:
    return seq.translate(COMP)[::-1]


def rand_seq(rng: random.Random, n: int) -> str:
    return "".join(rng.choices("ACGT", k=n))


def substitute(rng: random.Random, seq: str, n_subs: int) -> str:
    """Return seq with exactly n_subs substitutions at distinct random positions."""
    chars = list(seq)
    for pos in rng.sample(range(len(seq)), n_subs):
        chars[pos] = rng.choice([b for b in "ACGT" if b != chars[pos]])
    return "".join(chars)


def with_identity(rng: random.Random, seq: str, identity: float) -> str:
    return substitute(rng, seq, round((1 - identity) * len(seq)))


@dataclass(frozen=True)
class Read:
    name: str  # unique read name, e.g. "q123/1"
    seq: str
    src: str  # source sequence id
    start: int  # 0-based half-open interval on src
    end: int


def add_errors(rng: random.Random, seq: str, rate: float) -> str:
    if rate <= 0:
        return seq
    n = rng.binomialvariate(len(seq), rate)
    return substitute(rng, seq, n) if n else seq


def simulate_pairs(
    rng: random.Random, sources: dict[str, str], prefix: str, coverage: float = COVERAGE, err: float = 0.0
) -> list[Read]:
    """Paired 2 x 150 reads; R1 from the fragment's first end, R2 reverse complement of its last end."""
    reads: list[Read] = []
    n = 0
    for src, genome in sources.items():
        n_pairs = round(coverage * len(genome) / (2 * READ_LEN))
        for _ in range(n_pairs):
            ins = max(READ_LEN, round(rng.gauss(INSERT_MEAN, INSERT_SD)))
            s = rng.randrange(0, len(genome) - ins + 1)
            left, right = (s, s + READ_LEN), (s + ins - READ_LEN, s + ins)
            if rng.random() < 0.5:  # fragment from the forward strand
                r1 = (genome[left[0] : left[1]], left)
                r2 = (revcomp(genome[right[0] : right[1]]), right)
            else:
                r1 = (revcomp(genome[right[0] : right[1]]), right)
                r2 = (genome[left[0] : left[1]], left)
            for mate, (seq, (a, b)) in ((1, r1), (2, r2)):
                reads.append(Read(f"{prefix}{n}/{mate}", add_errors(rng, seq, err), src, a, b))
            n += 1
    return reads


def write_fastq(path: Path, reads: Iterable[Read], name_of: Any = None) -> None:
    with path.open("w") as handle:
        for r in reads:
            name = name_of(r) if name_of else r.name
            handle.write(f"@{name}\n{r.seq}\n+\n{'I' * len(r.seq)}\n")


def write_fasta(path: Path, records: Iterable[tuple[str, str]]) -> None:
    with path.open("w") as handle:
        for name, seq in records:
            handle.write(f">{name}\n{seq}\n")


# --- overlap truth -------------------------------------------------------------


class Intervals:
    """Template intervals per source, for the maximum overlap of a read with any one template."""

    def __init__(self, items: Iterable[tuple[str, int, int]]):
        self.by_src: dict[str, list[tuple[int, int]]] = {}
        for src, a, b in items:
            self.by_src.setdefault(src, []).append((a, b))
        for v in self.by_src.values():
            v.sort()
        self.starts = {k: [a for a, _ in v] for k, v in self.by_src.items()}
        self.maxlen = max((b - a for v in self.by_src.values() for a, b in v), default=0)

    def max_overlap(self, src: str, a: int, b: int) -> int:
        ivs = self.by_src.get(src)
        if not ivs:
            return 0
        lo = bisect.bisect_left(self.starts[src], a - self.maxlen)
        hi = bisect.bisect_left(self.starts[src], b)
        return max([min(b, te) - max(a, ts) for ts, te in ivs[lo:hi]] + [0])


def overlap_bin(ov: int) -> str:
    for lo, hi in zip(OVERLAP_BINS, [*OVERLAP_BINS[1:], 10**9], strict=True):
        if lo <= ov < hi:
            return "0" if hi == 1 else (f"{lo}-{hi - 1}" if hi < 10**9 else f">={lo}")
    raise ValueError(ov)


# --- KMA ----------------------------------------------------------------------


@dataclass
class KmaResult:
    ids: set[str]  # first whitespace token of each recruited query header (as targetAsm.pl)
    headers: list[str]  # full query headers from .frag column 7
    template_of: dict[str, str]  # first token -> template name (column 6)
    seconds: float
    peak_rss_kb: int


def timed(cmd: list[str], workdir: Path, label: str) -> tuple[float, int]:
    tfile = workdir / f"{label}.time"
    log = workdir / f"{label}.log"
    t0 = time.perf_counter()
    with log.open("w") as handle:
        proc = subprocess.run(["/usr/bin/time", "-v", "-o", str(tfile), *cmd], stdout=handle, stderr=subprocess.STDOUT)
    secs = time.perf_counter() - t0
    if proc.returncode != 0:
        raise RuntimeError(f"{' '.join(cmd)} failed ({proc.returncode}); see {log}")
    m = re.search(r"Maximum resident set size \(kbytes\): (\d+)", tfile.read_text())
    return secs, int(m.group(1)) if m else -1


def kma_index(kma: str, fasta: Path, prefix: Path) -> tuple[float, int]:
    return timed([kma, "index", "-i", str(fasta), "-o", str(prefix), "-m", "14"], prefix.parent, prefix.name + ".index")


def kma_map(kma: str, queries: list[Path], db: Path, out: Path, flags: list[str], threads: int) -> KmaResult:
    out.parent.mkdir(parents=True, exist_ok=True)
    cmd = [kma, "-i", *map(str, queries), "-o", str(out), "-tmp", "-t_db", str(db), *flags, "-t", str(threads)]
    secs, rss = timed(cmd, out.parent, out.name + ".map")
    ids: set[str] = set()
    headers: list[str] = []
    template_of: dict[str, str] = {}
    frag = Path(f"{out}.frag.gz")
    if frag.exists():
        with gzip.open(frag, "rt") as handle:
            for line in handle:
                fields = line.rstrip("\n").split("\t")
                header = fields[6]
                token = header.split()[0] if header.split() else header
                ids.add(token)
                headers.append(header)
                template_of[token] = fields[5]
    return KmaResult(ids, headers, template_of, secs, rss)


# --- metrics ------------------------------------------------------------------


def recruitment_rows(
    queries: list[Read], res: KmaResult, truth: Intervals, exclude: set[str], extra: dict[str, Any]
) -> list[dict[str, Any]]:
    """Recall per overlap bin; reads that are themselves templates are excluded."""
    counts: dict[str, list[int]] = {}
    for r in queries:
        if r.name in exclude:
            continue
        b = overlap_bin(truth.max_overlap(r.src, r.start, r.end))
        c = counts.setdefault(b, [0, 0])
        c[0] += 1
        c[1] += r.name in res.ids
    rows = []
    for b in [overlap_bin(x) for x in OVERLAP_BINS]:
        n, k = counts.get(b, [0, 0])
        rows.append({**extra, "overlap_bp": b, "reads": n, "recruited": k, "fraction": round(k / n, 4) if n else ""})
    return rows


def summary_row(
    queries: list[Read], res: KmaResult, truth: Intervals, exclude: set[str], extra: dict[str, Any]
) -> dict[str, Any]:
    eligible = hit = off = recruited = 0
    min_ov = None
    for r in queries:
        if r.name in exclude:
            continue
        ov = truth.max_overlap(r.src, r.start, r.end)
        got = r.name in res.ids
        if ov >= ELIGIBLE_BP:
            eligible += 1
            hit += got
        if got:
            recruited += 1
            off += ov == 0
            min_ov = ov if min_ov is None else min(min_ov, ov)
    return {
        **extra,
        "eligible_reads": eligible,
        "recall_ge38bp": round(hit / eligible, 4) if eligible else "",
        "recruited": recruited,
        "off_target_zero_overlap": off,
        "min_overlap_recruited": min_ov,
        "map_seconds": round(res.seconds, 2),
        "map_peak_rss_mb": round(res.peak_rss_kb / 1024, 1),
    }


def write_tsv(path: Path, rows: list[dict[str, Any]]) -> None:
    if not rows:
        return
    names = list(dict.fromkeys(k for row in rows for k in row))
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=names, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


# --- experiments ----------------------------------------------------------------


@dataclass
class Ctx:
    out: Path
    kma: str
    threads: int


def base_genome(seed: int = 1, length: int = 50_000) -> str:
    return rand_seq(random.Random(seed), length)


def pool_templates(reads: list[Read], regions: list[tuple[int, int]] | None = None) -> list[Read]:
    """Reads lying wholly inside a pool region: the recruited reads that become templates."""
    regions = regions or [REGION]
    return [r for r in reads if r.src == "g" and any(a <= r.start and r.end <= b for a, b in regions)]


def split_mates(reads: list[Read], d: Path, stem: str) -> list[Path]:
    paths = [d / f"{stem}_1.fastq", d / f"{stem}_2.fastq"]
    write_fastq(paths[0], (r for r in reads if r.name.endswith("/1")))
    write_fastq(paths[1], (r for r in reads if r.name.endswith("/2")))
    return paths


def e1(ctx: Ctx) -> dict[str, list[dict[str, Any]]]:
    d = ctx.out / "E1"
    d.mkdir(parents=True, exist_ok=True)
    genome = base_genome(length=500_000)
    bins: list[dict[str, Any]] = []
    summ: list[dict[str, Any]] = []
    for err in (0.0, 0.005, 0.01):
        rng = random.Random(100 + int(err * 1000))
        reads = simulate_pairs(rng, {"g": genome}, "q", err=err)
        templates = pool_templates(reads, E1_REGIONS)
        write_fasta(d / f"templates_e{err}.fa", ((t.name, t.seq) for t in templates))
        idx_s, idx_rss = kma_index(ctx.kma, d / f"templates_e{err}.fa", d / f"db_e{err}")
        queries = split_mates(reads, d, f"reads_e{err}")
        truth = Intervals(("g", t.start, t.end) for t in templates)
        exclude = {t.name for t in templates}
        for variant, flags in VARIANTS.items():
            res = kma_map(ctx.kma, queries, d / f"db_e{err}", d / f"map_e{err}_{variant}", flags, ctx.threads)
            extra = {"error_rate": err, "variant": variant, "templates": len(templates)}
            bins += recruitment_rows(reads, res, truth, exclude, extra)
            row = summary_row(reads, res, truth, exclude, extra)
            row["templates_rerecruited"] = round(sum(t.name in res.ids for t in templates) / len(templates), 4)
            row["index_seconds"], row["index_peak_rss_mb"] = round(idx_s, 2), round(idx_rss / 1024, 1)
            summ.append(row)
    return {"E1_recall_by_overlap": bins, "E1_summary": summ}


def e2(ctx: Ctx) -> dict[str, list[dict[str, Any]]]:
    """One 150 bp read template supported by k reads overlapping it by o bp, among B unrelated templates."""
    d = ctx.out / "E2"
    d.mkdir(parents=True, exist_ok=True)
    rng = random.Random(2)
    target = rand_seq(rng, 20_000)
    t0 = 10_000
    template = target[t0 : t0 + READ_LEN]
    background_genome = rand_seq(rng, 50_000)
    background_reads = [
        Read(f"bg{i}", background_genome[s : s + READ_LEN], "bg", s, s + READ_LEN)
        for i, s in enumerate(rng.randrange(0, 50_000 - READ_LEN) for _ in range(10_000))
    ]
    rows: list[dict[str, Any]] = []
    for n_bg in (0, 1_000, 100_000):
        fa = d / f"templates_bg{n_bg}.fa"
        write_fasta(fa, [("target_read", template), *((f"bgT{i}", rand_seq(rng, READ_LEN)) for i in range(n_bg))])
        kma_index(ctx.kma, fa, d / f"db_bg{n_bg}")
        for overlap in (40, 75, 110):
            for support in (1, 2, 5):
                s = t0 + READ_LEN - overlap  # reads extend to the right of the template
                support_reads = [
                    Read(f"sup{j}", target[s + j : s + j + READ_LEN], "t", s + j, s + j + READ_LEN)
                    for j in range(support)
                ]
                fq = d / f"q_bg{n_bg}_o{overlap}_k{support}.fastq"
                write_fastq(fq, [*support_reads, *background_reads])
                for variant in ("legacy", "no_gate"):
                    res = kma_map(
                        ctx.kma,
                        [fq],
                        d / f"db_bg{n_bg}",
                        d / f"map_{fq.stem}_{variant}",
                        VARIANTS[variant],
                        ctx.threads,
                    )
                    rows.append(
                        {
                            "background_templates": n_bg,
                            "overlap_bp": overlap,
                            "supporting_reads": support,
                            "variant": variant,
                            "supporting_recruited": sum(r.name in res.ids for r in support_reads),
                            "background_recruited": sum(r.name in res.ids for r in background_reads),
                        }
                    )
    return {"E2_significance": rows}


def e3(ctx: Ctx) -> dict[str, list[dict[str, Any]]]:
    d = ctx.out / "E3"
    d.mkdir(parents=True, exist_ok=True)
    genome = base_genome()
    rng = random.Random(3)
    region_seq = genome[REGION[0] : REGION[1]]
    identities = (0.99, 0.95, 0.90, 0.85, 0.80)
    sources = {"g": genome}
    flank = 2_000
    for ident in identities:
        sources[f"para{ident}"] = rand_seq(rng, flank) + with_identity(rng, region_seq, ident) + rand_seq(rng, flank)
    reads = simulate_pairs(rng, sources, "q")
    queries = split_mates(reads, d, "reads")
    templates = pool_templates(reads)
    truth = Intervals(("g", t.start, t.end) for t in templates)
    exclude = {t.name for t in templates}
    out: dict[str, list[dict[str, Any]]] = {"E3_paralogs": [], "E3_near_identical": []}

    def paralog_rows(res: KmaResult, label: str) -> None:
        for ident in identities:
            src = f"para{ident}"
            in_copy = [
                r for r in reads if r.src == src and min(r.end, flank + 3000) - max(r.start, flank) >= ELIGIBLE_BP
            ]
            out["E3_paralogs"].append(
                {
                    "templates": label,
                    "paralog_identity": ident,
                    "paralog_reads": len(in_copy),
                    "recruited": sum(r.name in res.ids for r in in_copy),
                    "fraction": round(sum(r.name in res.ids for r in in_copy) / len(in_copy), 4),
                }
            )

    # (a) read templates vs one contig-like template of the same region
    write_fasta(d / "templates_reads.fa", ((t.name, t.seq) for t in templates))
    write_fasta(d / "templates_contig.fa", [("region_contig", region_seq)])
    for label in ("reads", "contig"):
        kma_index(ctx.kma, d / f"templates_{label}.fa", d / f"db_{label}")
        res = kma_map(ctx.kma, queries, d / f"db_{label}", d / f"map_{label}", LEGACY_FLAGS, ctx.threads)
        paralog_rows(res, label)

    # (b) near-identical copies of every template (2 substitutions each), with and without -1t1
    alt = [(f"{t.name}_alt", substitute(rng, t.seq, 2)) for t in templates]
    write_fasta(d / "templates_alt.fa", [*((t.name, t.seq) for t in templates), *alt])
    kma_index(ctx.kma, d / "templates_alt.fa", d / "db_alt")
    for variant in ("legacy", "no_1t1"):
        for label, db in (("reads", "db_reads"), ("reads+near_identical", "db_alt")):
            res = kma_map(ctx.kma, queries, d / db, d / f"map_{label}_{variant}", VARIANTS[variant], ctx.threads)
            g_reads = [r for r in reads if r.src == "g"]
            row = summary_row(g_reads, res, truth, exclude, {"templates": label, "variant": variant})
            row["assigned_to_alt_copy"] = sum(1 for tpl in res.template_of.values() if tpl.endswith("_alt"))
            out["E3_near_identical"].append(row)
    return out


def e4(ctx: Ctx) -> dict[str, list[dict[str, Any]]]:
    """The same reads and templates under different header styles."""
    d = ctx.out / "E4"
    d.mkdir(parents=True, exist_ok=True)
    genome = base_genome()
    reads = simulate_pairs(random.Random(4), {"g": genome}, "q")
    templates = pool_templates(reads)

    def pair_mate(r: Read) -> tuple[int, int]:
        n, mate = r.name[1:].split("/")
        return int(n), int(mate)

    styles = {
        "slash": lambda r: r.name,
        "illumina": lambda r: f"A00123:8:HABCDEFXX:1:1101:{pair_mate(r)[0]}:1000 {pair_mate(r)[1]}:N:0:ACGTACGT",
        "sra": lambda r: f"SRR0000001.{pair_mate(r)[0]} {pair_mate(r)[0]} length={READ_LEN}",
        "slash_comment": lambda r: f"{r.name} BC:Z:ACGT extra=1",
    }
    write_fasta(d / "templates.fa", ((f"{t.name} template with spaces len={READ_LEN}", t.seq) for t in templates))
    kma_index(ctx.kma, d / "templates.fa", d / "db")
    rows: list[dict[str, Any]] = []
    reference: set[str] | None = None
    for style, name_of in styles.items():
        r1, r2 = d / f"{style}_1.fastq", d / f"{style}_2.fastq"
        write_fastq(r1, (r for r in reads if r.name.endswith("/1")), name_of)
        write_fastq(r2, (r for r in reads if r.name.endswith("/2")), name_of)
        res = kma_map(ctx.kma, [r1, r2], d / "db", d / f"map_{style}", LEGACY_FLAGS, ctx.threads)
        full = set(res.headers)
        by_header: dict[str, list[Read]] = {}
        for r in reads:
            by_header.setdefault(name_of(r), []).append(r)
        # a header shared by both mates (SRA style) cannot say which mate matched; count both
        recruited_reads = {r.name for h in full for r in by_header.get(h, [])}
        if reference is None:
            reference = recruited_reads
        tokens = {name_of(r).split()[0] for r in reads}
        rows.append(
            {
                "style": style,
                "example_header": name_of(reads[0]),
                "frag_col7_is_full_header": all(h in by_header for h in full),
                "headers_shared_by_both_mates": sum(len(v) > 1 for v in by_header.values()),
                "recruited_reads": len(recruited_reads),
                "same_reads_as_slash": recruited_reads == reference,
                "recruited_fragments": len({n.split("/")[0] for n in recruited_reads}),
                "distinct_first_tokens_in_input": len(tokens),
                "reads_in_input": len(reads),
                "mates_share_first_token": len(tokens) == len(reads) // 2,
                "template_names_in_frag": next(iter(res.template_of.values()), ""),
            }
        )
    return {"E4_headers": rows}


def internal_id(fragment: int, mate: int) -> str:
    """Mate-specific internal read identifier (plan D45): no spaces, no '/', reversible via a table."""
    return f"x{fragment}_{mate}"


def e7(ctx: Ctx) -> dict[str, list[dict[str, Any]]]:
    """Internal mate-specific identifiers: preserved by KMA and mapped back exactly (D45)."""
    d = ctx.out / "E7"
    d.mkdir(parents=True, exist_ok=True)
    genome = base_genome()
    reads = simulate_pairs(random.Random(7), {"g": genome}, "q")
    templates = pool_templates(reads)
    truth = Intervals(("g", t.start, t.end) for t in templates)
    write_fasta(d / "templates.fa", ((t.name, t.seq) for t in templates))
    kma_index(ctx.kma, d / "templates.fa", d / "db")

    def frag_mate(r: Read) -> tuple[int, int]:
        n, mate = r.name[1:].split("/")
        return int(n), int(mate)

    styles = {
        "slash": lambda r: r.name,
        "illumina": lambda r: f"A00123:8:HABCDEFXX:1:1101:{frag_mate(r)[0]}:1000 {frag_mate(r)[1]}:N:0:ACGTACGT",
        "sra": lambda r: f"SRR0000001.{frag_mate(r)[0]} {frag_mate(r)[0]} length={READ_LEN}",
    }
    rows: list[dict[str, Any]] = []
    for style, name_of in styles.items():
        # original files, as a user would provide them
        originals = [d / f"{style}_orig_1.fastq", d / f"{style}_orig_2.fastq"]
        for mate, path in ((1, originals[0]), (2, originals[1])):
            write_fastq(path, (r for r in reads if frag_mate(r)[1] == mate), name_of)
        # internal copies: header replaced by the internal id; table internal id -> (file, record index, header)
        table: dict[str, tuple[int, int, str]] = {}
        for gz in (False, True):
            internal = [d / f"{style}_int{'_gz' if gz else ''}_{m}.fastq{'.gz' if gz else ''}" for m in (1, 2)]
            for mate, (src, dst) in enumerate(zip(originals, internal, strict=True), start=1):
                lines = src.read_text().splitlines()
                out_lines = []
                for i in range(0, len(lines), 4):
                    header = lines[i][1:]
                    iid = internal_id(i // 4, mate)
                    table[iid] = (mate, i // 4, header)
                    out_lines += [f"@{iid}", lines[i + 1], "+", lines[i + 3]]
                text = "\n".join(out_lines) + "\n"
                if gz:
                    with gzip.open(dst, "wt") as handle:
                        handle.write(text)
                else:
                    dst.write_text(text)
            res_int = kma_map(ctx.kma, internal, d / "db", d / f"map_{style}_int{'_gz' if gz else ''}", LEGACY_FLAGS, 1)
            res_orig = kma_map(ctx.kma, originals, d / "db", d / f"map_{style}_orig", LEGACY_FLAGS, 1)
            # map back: internal id -> original read (via mate file and record index)
            by_file = [[r for r in reads if frag_mate(r)[1] == m] for m in (1, 2)]
            back = {iid: by_file[table[iid][0] - 1][table[iid][1]] for iid in res_int.headers if iid in table}
            recruited_orig_headers = {name_of(r) for r in back.values()}
            # reversibility: rebuild the original FASTQ from the internal copy and the table
            rebuilt_equal = True
            for src, dst in zip(originals, internal, strict=True):
                opener = gzip.open if gz else open
                with opener(dst, "rt") as handle:
                    lines = handle.read().splitlines()
                rebuilt = [f"@{table[lines[i][1:]][2]}" if i % 4 == 0 else lines[i] for i in range(len(lines))]
                rebuilt_equal &= "\n".join(rebuilt) + "\n" == src.read_text()
            rows.append(
                {
                    "style": style,
                    "gzip_input": gz,
                    "frag_col7_all_internal_ids": all(h in table for h in res_int.headers),
                    "internal_ids_recruited": len(set(res_int.headers)),
                    "mapped_back": len(back),
                    "same_original_headers_as_unrenamed_run": recruited_orig_headers == set(res_orig.headers),
                    "recruited_mates_overlapping_templates": round(
                        sum(truth.max_overlap(r.src, r.start, r.end) >= 20 for r in back.values()) / max(1, len(back)),
                        4,
                    ),
                    "r1_direct": sum(table[i][0] == 1 for i in back),
                    "r2_direct": sum(table[i][0] == 2 for i in back),
                    "fastq_rebuilt_byte_identical": rebuilt_equal,
                }
            )
    return {"E7_internal_ids": rows}


def e5(ctx: Ctx) -> dict[str, list[dict[str, Any]]]:
    """Graph-segment-like templates over the region vs one contig-like template."""
    d = ctx.out / "E5"
    d.mkdir(parents=True, exist_ok=True)
    genome = base_genome()
    rng = random.Random(5)
    region_seq = genome[REGION[0] : REGION[1]]
    sources = {"g": genome}
    flank = 2_000
    for ident in (0.95, 0.90):
        sources[f"para{ident}"] = rand_seq(rng, flank) + with_identity(rng, region_seq, ident) + rand_seq(rng, flank)
    a0, a1 = REGION

    def tiles(length: int, step: int, lo: int = a0, hi: int = a1) -> list[tuple[int, int]]:
        out, s = [], lo
        while s < hi:
            out.append((s, min(s + length, hi)))
            if s + length >= hi:
                break
            s += step
        return out

    sets: dict[str, list[tuple[int, int]]] = {"contig_3000": [(a0, a1)]}
    for length in (50, 100, 200, 300, 500):
        sets[f"tiled_{length}"] = tiles(length, length)
        mid = (a0 + a1) // 2
        sets[f"single_{length}"] = [(mid - length // 2, mid - length // 2 + length)]
    for length in (100, 200, 300, 500):  # adjacent segments share 87 bp, as in a k = 87 de Bruijn graph
        sets[f"tiled_{length}_k87overlap"] = tiles(length, length - 87)
    sets["mixed_1000+tiled_100"] = [
        *tiles(100, 100, a0, a0 + 1000),
        (a0 + 1000, a0 + 2000),
        *tiles(100, 100, a0 + 2000, a1),
    ]

    rows: list[dict[str, Any]] = []
    for err in (0.0, 0.01):
        reads = simulate_pairs(random.Random(50 + int(err * 1000)), sources, "q", err=err)
        queries = split_mates(reads, d, f"reads_e{err}")
        region_truth = Intervals([("g", a0, a1)])
        for label, ivs in sets.items():
            stem = f"{label}_e{err}"
            write_fasta(d / f"{stem}.fa", ((f"seg{i}_{a}_{b}", genome[a:b]) for i, (a, b) in enumerate(ivs)))
            kma_index(ctx.kma, d / f"{stem}.fa", d / f"db_{stem}")
            res = kma_map(ctx.kma, queries, d / f"db_{stem}", d / f"map_{stem}", LEGACY_FLAGS, ctx.threads)
            covered = Intervals(("g", a, b) for a, b in ivs)  # what the templates actually cover
            g_reads = [r for r in reads if r.src == "g"]
            row = summary_row(
                g_reads, res, covered, set(), {"error_rate": err, "templates": label, "n_templates": len(ivs)}
            )
            row["recall_vs_region_ge38bp"] = summary_row(g_reads, res, region_truth, set(), {})["recall_ge38bp"]
            for ident in (0.95, 0.90):
                src = f"para{ident}"
                in_copy = [
                    r for r in reads if r.src == src and min(r.end, flank + 3000) - max(r.start, flank) >= ELIGIBLE_BP
                ]
                row[f"paralog{ident}_fraction"] = round(sum(r.name in res.ids for r in in_copy) / len(in_copy), 4)
            rows.append(row)
    return {"E5_segments": rows}


def e6(ctx: Ctx) -> dict[str, list[dict[str, Any]]]:
    """Index and mapping cost for 10^3-10^6 read templates; 200,000 query reads."""
    d = ctx.out / "E6"
    d.mkdir(parents=True, exist_ok=True)
    rng = random.Random(6)
    genome = rand_seq(rng, 5_000_000)
    reads = simulate_pairs(rng, {"g": genome}, "q")  # 1,000,000 reads at 30x
    queries = rng.sample(reads, 200_000)
    write_fastq(d / "queries.fastq", queries)
    rows: list[dict[str, Any]] = []
    for n in (1_000, 10_000, 100_000, 1_000_000):
        chosen = reads if n >= len(reads) else rng.sample(reads, n)
        fa = d / f"templates_{n}.fa"
        write_fasta(fa, ((t.name, t.seq) for t in chosen))
        idx_s, idx_rss = kma_index(ctx.kma, fa, d / f"db_{n}")
        res = kma_map(ctx.kma, [d / "queries.fastq"], d / f"db_{n}", d / f"map_{n}", LEGACY_FLAGS, ctx.threads)
        index_bytes = sum(p.stat().st_size for p in d.glob(f"db_{n}.*"))
        rows.append(
            {
                "templates": len(chosen),
                "template_mb": round(len(chosen) * READ_LEN / 1e6, 1),
                "index_seconds": round(idx_s, 2),
                "index_peak_rss_mb": round(idx_rss / 1024, 1),
                "index_files_mb": round(index_bytes / 1e6, 1),
                "query_reads": len(queries),
                "map_seconds": round(res.seconds, 2),
                "map_peak_rss_mb": round(res.peak_rss_kb / 1024, 1),
                "recruited": len(res.ids),
                "threads": ctx.threads,
            }
        )
        for p in d.glob(f"db_{n}.*"):
            p.unlink()  # keep disk use bounded
        fa.unlink()
    return {"E6_scaling": rows}


EXPERIMENTS = {"E1": e1, "E2": e2, "E3": e3, "E4": e4, "E5": e5, "E6": e6, "E7": e7}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("out_dir", type=Path)
    parser.add_argument("--kma", default="kma")
    parser.add_argument("--only", default=",".join(EXPERIMENTS))
    parser.add_argument("--threads", type=int, default=1)
    args = parser.parse_args()
    ctx = Ctx(args.out_dir.resolve(), args.kma, args.threads)
    ctx.out.mkdir(parents=True, exist_ok=True)
    version = subprocess.run([args.kma, "-v"], capture_output=True, text=True).stdout.strip()
    results_dir = ctx.out / "results"
    results_dir.mkdir(exist_ok=True)
    meta = {"kma": version, "flags": LEGACY_FLAGS, "threads": args.threads, "experiments": {}}
    for name in args.only.split(","):
        t0 = time.perf_counter()
        tables = EXPERIMENTS[name](ctx)
        for table, rows in tables.items():
            write_tsv(results_dir / f"{table}.tsv", rows)
        meta["experiments"][name] = {"seconds": round(time.perf_counter() - t0, 1), "tables": list(tables)}
        print(f"{name} done in {meta['experiments'][name]['seconds']} s", flush=True)
    (results_dir / f"meta_{'_'.join(args.only.split(','))}.json").write_text(json.dumps(meta, indent=2) + "\n")


if __name__ == "__main__":
    main()
