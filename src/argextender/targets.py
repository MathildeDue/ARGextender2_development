"""Seed references from ARGprofiler's upstream detection (plan D2, seed source D52).

ARGprofiler maps the reads against the complete PanRes with KMA
(`kma -ipe R1 R2 -i S -t_db panres -ef -1t1 -nf -vcf -sam -matrix`). Every
PanRes gene that receives reads gets one row in `<sample>.mapstat`: KMA's `##`
header lines, a `# refSequence ...` column-header line and one row per gene,
whose first column is the KMA template name.

ARGextender 2.0 takes **all** genes of the unfiltered `mapstat` as seeds (D52):
their PanRes sequences are the round-0 targets and the selection database. No
identity, coverage or depth threshold is applied. The upstream statistics of
every seed are recorded (`seed_statistics`, written to `<prefix>.seeds.tsv`),
computed with the same formulas as ARGprofiler's `mapstatFilters.R`, for
transparency only. The filter's output, `<sample>.mapstat.filtered`, is
recognised by the columns the filter appends and refused. Every listed name must
exist in the PanRes FASTA, otherwise the run stops with a clear error.
"""

from __future__ import annotations

from pathlib import Path

from argextender.errors import InputError

# columns that ARGprofiler's mapstatFilters.R appends to its filtered output
FILTER_COLUMNS = (
    "meanDepthCovered",
    "spuriosCovRatio",
    "FragReadRatio",
    "meanMapScore",
    "readConsensRefIdentity",
    "readRefIdentity",
    "depthCV",
    "propCovered",
)


def read_mapstat(mapstat: Path) -> tuple[dict[str, str], list[dict[str, str]]]:
    """KMA's `##` header fields and the data rows (dicts keyed by the column header) of a mapstat."""
    meta: dict[str, str] = {}
    columns: list[str] = []
    rows: list[dict[str, str]] = []
    for line in mapstat.read_text().splitlines():
        if line.startswith("##"):
            key, _, value = line[2:].strip().partition("\t")
            meta[key.strip()] = value.strip()
        elif line.startswith("#"):
            columns = [c.strip() for c in line[1:].split("\t")]
        elif line.strip():
            fields = line.split("\t")
            rows.append(dict(zip(columns or ["refSequence"], fields, strict=False)))
    filtered = [c for c in FILTER_COLUMNS if c in columns]
    if filtered:
        raise InputError(
            f"{mapstat} is a filtered mapstat (it has the columns {', '.join(filtered)} added by mapstatFilters.R); "
            "ARGextender 2.0 takes the unfiltered KMA <sample>.mapstat (D52)"
        )
    return meta, rows


def detected_references(mapstat: Path) -> list[str]:
    """Reference names of the data rows of an unfiltered mapstat, in file order, without duplicates."""
    names: list[str] = []
    for row in read_mapstat(mapstat)[1]:
        name = row.get("refSequence", "").strip()
        if name and name not in names:
            names.append(name)
    return names


STAT_COLUMNS = (
    "seed",
    "length",
    "readCount",
    "fragmentCount",
    "readCountAln",
    "fragmentCountAln",
    "refCoveredPositions",
    "coverage",
    "readRefIdentity",
    "consensusIdentity",
    "meanDepth",
    "spuriousCovRatio",
)


def seed_statistics(mapstat: Path, seeds: list[tuple[str, str]]) -> list[dict[str, object]]:
    """The upstream detection statistics of every seed (recorded, never used to select).

    Derived values use the formulas of mapstatFilters.R: coverage = refCoveredPositions / length;
    readRefIdentity = (bpTotal - snpSum - insertSum - deletionSum) / bpTotal; consensusIdentity =
    refConsensusSum / refCoveredPositions; meanDepth = bpTotal / length; spuriousCovRatio =
    nucHighDepthVariance / refCoveredPositions. Columns missing from the file are left empty.
    """
    rows = {r.get("refSequence", "").strip(): r for r in read_mapstat(mapstat)[1]}

    def num(r: dict[str, str], key: str) -> float | None:
        try:
            return float(r[key])
        except (KeyError, ValueError):
            return None

    def ratio(a: float | None, b: float | None) -> float | str:
        return round(a / b, 4) if a is not None and b else ""

    out: list[dict[str, object]] = []
    for header, seq in seeds:
        name = header.split()[0]
        r = rows.get(header) or rows.get(name) or {}
        bp, covered = num(r, "bpTotal"), num(r, "refCoveredPositions")
        diffs = [num(r, k) for k in ("snpSum", "insertSum", "deletionSum")]
        agree = bp - sum(d for d in diffs if d is not None) if bp is not None and None not in diffs else None
        out.append(
            {
                "seed": name,
                "length": len(seq),
                **{k: r.get(k, "") for k in ("readCount", "fragmentCount", "readCountAln", "fragmentCountAln")},
                "refCoveredPositions": r.get("refCoveredPositions", ""),
                "coverage": ratio(covered, len(seq)),
                "readRefIdentity": ratio(agree, bp),
                "consensusIdentity": ratio(num(r, "refConsensusSum"), covered),
                "meanDepth": ratio(bp, len(seq)),
                "spuriousCovRatio": ratio(num(r, "nucHighDepthVariance"), covered),
            }
        )
    return out


def write_seed_statistics(stats: list[dict[str, object]], path: Path) -> None:
    with path.open("w") as h:
        h.write("\t".join(STAT_COLUMNS) + "\n")
        h.writelines("\t".join(str(r.get(c, "")) for c in STAT_COLUMNS) + "\n" for r in stats)


def read_fasta_records(path: Path) -> list[tuple[str, str]]:
    """(header line without '>', sequence) of every record, sequences joined, in file order."""
    records: list[tuple[str, list[str]]] = []
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            records.append((line[1:].strip(), []))
        elif records and line.strip():
            records[-1][1].append(line.strip())
    return [(h, "".join(s)) for h, s in records]


def select_seeds(names: list[str], panres: Path) -> list[tuple[str, str]]:
    """The PanRes records of the detected references, in detection order.

    A name matches a record whose full header equals it (KMA template names
    are the full header line), or failing that whose first header token does.
    """
    records = read_fasta_records(panres)
    by_header = {h: (h, s) for h, s in records}
    by_token: dict[str, tuple[str, str]] = {}
    for h, s in records:
        by_token.setdefault(h.split()[0], (h, s))
    missing = [n for n in names if n not in by_header and n not in by_token]
    if missing:
        shown = ", ".join(missing[:10]) + (" ..." if len(missing) > 10 else "")
        raise InputError(f"{len(missing)} detected reference(s) not found in {panres}: {shown}")
    return [by_header.get(n) or by_token[n] for n in names]


def write_seeds(seeds: list[tuple[str, str]], path: Path) -> None:
    path.write_text("".join(f">{h}\n{s}\n" for h, s in seeds))
