"""Stopping rules with explicit round accounting (plan §8, D33; M3 plan §1).

Round 0 is the first recruitment + assembly from the seeds; rounds 1, 2, ...
are the loop rounds. The rules decide after each completed round whether to
stop and record why (`stopped_by`). The round counter is authoritative: no
rule can run past its limit.

- `legacy-corrected` (compat): the intended legacy rule, as in the
  stopping-corrected comparator. Stop after loop round r if Σ readCountAln of
  round r does not exceed the best value of loop rounds 1..r-1 (starting at 0;
  round 0 is never compared), if the round selected no targets, or if r equals
  the positive limit `max_loop_rounds` (legacy `iter`; None = no limit, legacy
  `iter < 0`).
- `fixed-rounds` (the A/B/C comparison, D33): exactly `max_loop_rounds` loop
  rounds unless the targets become empty.
"""

from __future__ import annotations

from dataclasses import dataclass

STOP_RULES = ("legacy-corrected", "fixed-rounds")


@dataclass
class StopState:
    rule: str
    max_loop_rounds: int | None  # None: no limit (only for legacy-corrected)
    best: int = 0
    stopped_by: str | None = None

    def __post_init__(self) -> None:
        if self.rule not in STOP_RULES:
            raise ValueError(f"unknown stop rule {self.rule!r}; choose one of {STOP_RULES}")
        if self.rule == "fixed-rounds" and self.max_loop_rounds is None:
            raise ValueError("fixed-rounds needs a number of rounds")
        if self.max_loop_rounds is not None and self.max_loop_rounds < 0:
            raise ValueError("the number of loop rounds must be >= 0")

    def after_round_zero(self, targets_empty: bool) -> bool:
        """True if the loop must not start."""
        if targets_empty:
            self.stopped_by = "empty_target"
        elif self.max_loop_rounds == 0:
            self.stopped_by = "max_rounds"
        return self.stopped_by is not None

    def after_loop_round(self, loop_round: int, read_count_aln: int, targets_empty: bool) -> bool:
        """Record loop round `loop_round` (1-based); True if the run stops after it."""
        reasons = []
        if self.rule == "legacy-corrected":
            if read_count_aln > self.best:
                self.best = read_count_aln
            else:
                reasons.append("no_improvement")
        if self.max_loop_rounds is not None and loop_round >= self.max_loop_rounds:
            reasons.append("max_rounds")
        if targets_empty:
            reasons.append("empty_target")
        if reasons:
            self.stopped_by = "+".join(reasons)
        return bool(reasons)


def legacy_iter_to_limit(iterations: int) -> int | None:
    """targetAsm.pl's `iter` argument -> loop-round limit (iter < 0: no limit)."""
    return None if iterations < 0 else iterations
