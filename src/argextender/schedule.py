"""Assembly schedules A, B(N) and C (plan §6, `docs/planning/08_ABC_plan.md`).

Recruitment rounds are numbered 1..total_rounds in A/B/C reports; round k is
the workflow's internal round k - 1 (`round_<k-1>` directories, `rounds.tsv`
column `round`), so the legacy counting of `compat` (round 0 + `iter` loop
rounds) is unchanged. Every schedule performs one KMA recruitment pass per
round; only the rounds after which the pool is assembled differ:

  A     after every round
  B(N)  after rounds N, 2N, ... and always after the last round
  C     after the last round only
  T     after every round, as A; recruitment uses only the 400 bp ends of the
        previous round's selected contigs, and the complete contigs go to
        SPAdes as --trusted-contigs
"""

from __future__ import annotations

from dataclasses import dataclass

SCHEDULES = ("A", "B", "C", "T")


@dataclass(frozen=True)
class Schedule:
    name: str
    total_rounds: int
    assemble_every: int | None = None  # B only

    def __post_init__(self) -> None:
        if self.name not in SCHEDULES:
            raise ValueError(f"unknown schedule {self.name!r}; choose one of {SCHEDULES}")
        if self.total_rounds < 1:
            raise ValueError("total_rounds must be >= 1")
        if (self.name == "B") != (self.assemble_every is not None):
            raise ValueError("assemble_every is required for schedule B and only applies to B")
        if self.assemble_every is not None and self.assemble_every < 1:
            raise ValueError("assemble_every must be >= 1")

    def assemble_after(self, k: int) -> bool:
        """Is the pool assembled after recruitment round k (1-based)?"""
        if not 1 <= k <= self.total_rounds:
            raise ValueError(f"round {k} outside 1..{self.total_rounds}")
        if self.name in ("A", "T") or k == self.total_rounds:
            return True
        return self.name == "B" and self.assemble_every is not None and k % self.assemble_every == 0

    def assembly_rounds(self) -> list[int]:
        return [k for k in range(1, self.total_rounds + 1) if self.assemble_after(k)]

    @property
    def label(self) -> str:
        return f"B({self.assemble_every})" if self.name == "B" else self.name
