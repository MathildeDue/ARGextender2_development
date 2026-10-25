"""Seed references from ARGprofiler's upstream detection (plan D2).

ARGprofiler maps the reads against PanRes with KMA and filters the mapstat
with `prerequisites/mapstat_filtering/mapstatFilters.R` (coverage, identity,
spurious coverage, depth). The result, `<sample>.mapstat.filtered`, keeps
KMA's `##` header lines, a `# refSequence ...` column-header line and one row
per detected reference, whose first column is the KMA template name. The
pipeline runs ARGextender only if a data row exists (`grep -v "#"`).

The detected references' sequences, taken from the PanRes FASTA, are the
seeds: the round-0 targets and the selection database. Every detected name
must exist in the FASTA, otherwise the run stops with a clear error.
"""

from __future__ import annotations

from pathlib import Path

from argextender.errors import InputError


def detected_references(mapstat_filtered: Path) -> list[str]:
    """Reference names of the data rows of a mapstat.filtered file, in file order, without duplicates."""
    names: list[str] = []
    for line in mapstat_filtered.read_text().splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        name = line.split("\t", 1)[0].strip()
        if name and name not in names:
            names.append(name)
    return names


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
