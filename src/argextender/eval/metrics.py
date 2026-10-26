"""Evaluation metrics (definitions: docs/planning/03_evaluation_spec.md §3-5).

All thresholds are provisional (user approval 2026-10-21, plan P9) until the
evaluation specification is finalised; they are defined once, here.
"""

from __future__ import annotations

from collections.abc import Iterable, Mapping
from dataclasses import dataclass, field

from argextender.eval.align import FlankAgreement, GeneHit, find_gene, flank_agreement, revcomp
from argextender.eval.truth import Instance, ReadOrigin, Truth

WINDOW_BP = 100  # flank identity window
MAX_DIFF = 1  # differences allowed per window (>= 99% identity)
CANDIDATE_IDENTITY = 0.90  # a candidate ARG hit: >= 90% identity ...
MIN_HIT_BP = 100  # ... over >= 100 bp
COMPLETE_COVERAGE = 0.90  # a recovered ARG covers >= 90% of the gene ...
RECOVERED_IDENTITY = 0.99  # ... at >= 99% identity to its assigned source occurrence (not to the PanRes seed)
COVERAGE_FLOOR = 5.0  # replicon coverage for a recoverable instance
FLANK_CAP_BP = 5_000  # per side, for the primary metric
CONTEXT_FLANK_BP = 1_000  # distinct contexts differ within this distance of the gene
CONTEXT_RECOVERED_BP = 500  # a context counts as recovered with >= 500 correct bp on one side
RECRUITMENT_WINDOWS = (1_000, 5_000, 10_000, 20_000)


@dataclass(frozen=True)
class ContigAssessment:
    """One (contig, gene family) pair: the contig's candidate hit and its flanks against the assigned instance."""

    contig: str
    instance: str | None  # assigned instance (best total correct flank), None if no candidate hit
    hit: GeneHit | None
    up: FlankAgreement | None
    down: FlankAgreement | None
    tied: tuple[str, ...] = ()  # other instances that score exactly as well (ambiguous assignment)

    @property
    def correct(self) -> int:
        return (self.up.correct if self.up else 0) + (self.down.correct if self.down else 0)

    @property
    def incorrect(self) -> int:
        return (self.up.incorrect if self.up else 0) + (self.down.incorrect if self.down else 0)

    @property
    def unscored(self) -> int:
        return (self.up.unscored if self.up else 0) + (self.down.unscored if self.down else 0)

    @property
    def recovered(self) -> bool:
        """Fully recovered ARG (spec §3.1), as opposed to a mere candidate hit."""
        return (
            self.hit is not None and self.hit.coverage >= COMPLETE_COVERAGE and self.hit.identity >= RECOVERED_IDENTITY
        )


def assess_contig(name: str, seq: str, truth: Truth, instances: Iterable[Instance] | None = None) -> ContigAssessment:
    """Assign a contig to the instance whose true context it matches best and measure its flanks.

    Flanks are measured only on sides where the hit reaches the gene's end
    (a contig that ends inside the gene has no flank on that side). Instances
    that score identically are recorded in `tied` (spec §3.2); the contig is
    credited to the first of them in instance-id order, a fixed rule that does
    not depend on the strategy being evaluated.
    """
    best: ContigAssessment | None = None
    best_key = (-1, -1.0)
    tied: list[str] = []
    for inst in sorted(instances if instances is not None else truth.instances, key=lambda i: i.id):
        gene = truth.gene_sequence(inst)
        hit = find_gene(seq, gene, min_identity=CANDIDATE_IDENTITY, min_length=MIN_HIT_BP)
        if hit is None:
            continue
        oriented = seq if hit.strand == "+" else revcomp(seq)
        # gene-forward contig coordinates of the hit
        c0, c1 = (
            (hit.contig_start, hit.contig_end)
            if hit.strand == "+"
            else (len(seq) - hit.contig_end, len(seq) - hit.contig_start)
        )
        up = down = None
        if hit.gene_start == 0:
            q = revcomp(oriented[:c0])
            up = flank_agreement(q, truth.context(inst, "up", len(q) + 50), WINDOW_BP, MAX_DIFF)
        if hit.gene_end == hit.gene_length:
            q = oriented[c1:]
            down = flank_agreement(q, truth.context(inst, "down", len(q) + 50), WINDOW_BP, MAX_DIFF)
        cand = ContigAssessment(name, inst.id, hit, up, down)
        key = (cand.correct, hit.identity)
        if key > best_key:
            best, best_key, tied = cand, key, []
        elif key == best_key:
            tied.append(inst.id)
    if best is None:
        return ContigAssessment(name, None, None, None, None)
    return ContigAssessment(best.contig, best.instance, best.hit, best.up, best.down, tuple(tied))


def gene_families(truth: Truth, instances: Iterable[Instance]) -> dict[str, str]:
    """Instance -> family id, for assessing a contig once per family (spec §3.2).

    Instances share a family if they are in the same PanRes gene cluster, or,
    where a cluster is unknown, if their genes align at >= 90% identity.
    """
    insts = list(instances)
    parent = {i.id: i.id for i in insts}

    def find(x: str) -> str:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for a in range(len(insts)):
        for b in range(a + 1, len(insts)):
            ia, ib = insts[a], insts[b]
            if ia.gene_cluster and ib.gene_cluster:
                same = ia.gene_cluster == ib.gene_cluster
            else:
                same = (
                    find_gene(truth.gene_sequence(ia), truth.gene_sequence(ib), min_identity=CANDIDATE_IDENTITY)
                    is not None
                )
            if same:
                parent[find(ia.id)] = find(ib.id)
    return {i.id: find(i.id) for i in insts}


def assess_contig_all(name: str, seq: str, truth: Truth, instances: Iterable[Instance]) -> list[ContigAssessment]:
    """One assessment per gene family the contig carries (a contig may carry several different ARGs)."""
    insts = list(instances)
    fam_of = gene_families(truth, insts)
    families: dict[str, list[Instance]] = {}
    for inst in insts:
        families.setdefault(fam_of[inst.id], []).append(inst)
    out = []
    for members in families.values():
        a = assess_contig(name, seq, truth, members)
        if a.instance is not None:
            out.append(a)
    return out


@dataclass
class InstanceResult:
    instance: str
    recoverable: bool
    candidate: bool = False  # some contig has a candidate hit assigned to this instance
    recovered: bool = False  # some assigned contig recovers the ARG fully (spec §3.1)
    best_contig: str | None = None
    correct_up: int = 0
    correct_down: int = 0

    def capped_total(self, cap: int = FLANK_CAP_BP) -> int:
        return min(self.correct_up, cap) + min(self.correct_down, cap)


@dataclass
class SampleEvaluation:
    contigs: list[ContigAssessment]
    instances: dict[str, InstanceResult]
    contexts: dict[str, str]  # instance -> context id
    extra: dict[str, float] = field(default_factory=dict)

    @property
    def flank_precision(self) -> float | None:
        """Correct / (correct + incorrect) over all assessed (contig, family) pairs; unscored bases excluded."""
        correct = sum(c.correct for c in self.contigs if c.instance)
        total = correct + sum(c.incorrect for c in self.contigs if c.instance)
        return correct / total if total else None

    @property
    def primary_metric(self) -> float | None:
        """Mean capped correct flank (up + down) over recoverable instances (spec §4.1)."""
        rec = [r for r in self.instances.values() if r.recoverable]
        return sum(r.capped_total() for r in rec) / len(rec) if rec else None

    @property
    def instance_recall(self) -> float | None:
        """Fraction of recoverable instances that are fully recovered (not merely candidates)."""
        rec = [r for r in self.instances.values() if r.recoverable]
        return sum(r.recovered for r in rec) / len(rec) if rec else None

    @property
    def candidate_rate(self) -> float | None:
        rec = [r for r in self.instances.values() if r.recoverable]
        return sum(r.candidate for r in rec) / len(rec) if rec else None

    @property
    def ambiguous_assignments(self) -> int:
        return sum(1 for c in self.contigs if c.tied)

    @property
    def context_recall(self) -> float | None:
        rec = {r.instance for r in self.instances.values() if r.recoverable}
        all_ctx = {self.contexts[i] for i in rec}
        found = {
            self.contexts[i]
            for i in rec
            if max(self.instances[i].correct_up, self.instances[i].correct_down) >= CONTEXT_RECOVERED_BP
        }
        return len(found) / len(all_ctx) if all_ctx else None


def context_groups(truth: Truth, flank: int = CONTEXT_FLANK_BP) -> dict[str, str]:
    """Group instances of the same gene family whose flanks agree (spec §3.4); returns instance -> context id."""
    fam = gene_families(truth, truth.instances)
    parent = {i.id: i.id for i in truth.instances}

    def find(x: str) -> str:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    insts = truth.instances
    for a in range(len(insts)):
        for b in range(a + 1, len(insts)):
            ia, ib = insts[a], insts[b]
            if fam[ia.id] != fam[ib.id]:
                continue
            same = all(
                flank_agreement(truth.context(ia, side, flank), truth.context(ib, side, flank)).correct >= flank
                for side in ("up", "down")
            )
            if same:
                parent[find(ia.id)] = find(ib.id)
    return {i.id: find(i.id) for i in insts}


def target_instances(
    truth: Truth,
    seed_ids: Iterable[str] | None = None,
    clusters: Mapping[str, str] | None = None,
    rule: str = "cluster",
    seed_sequences: Mapping[str, str] | None = None,
) -> list[Instance]:
    """The PanRes ARG instances a run seeded with `seed_ids` should recover (spec §3.5).

    rule "cluster" (default): instances in PanRes whose PanRes gene cluster is a
    seed's cluster (alleles of the seed); cluster of a gene from `clusters`
    (PanRes metadata) or from the truth's instances. Homologs that are not PanRes
    genes never qualify. rule "gene": exactly the seed genes. rule "identity"
    (only where no cluster information exists; flagged in reports): >= 90%
    identity to a seed sequence. `seed_ids` None = every PanRes instance.
    """
    in_db = [i for i in truth.instances if i.in_database]
    if seed_ids is None:
        return in_db
    seeds = set(seed_ids)
    if rule == "gene":
        return [i for i in in_db if i.gene_id in seeds]
    if rule == "identity":
        if seed_sequences is None:
            raise ValueError("rule 'identity' needs seed_sequences")
        return [
            i
            for i in in_db
            if any(
                find_gene(truth.gene_sequence(i), s, min_identity=CANDIDATE_IDENTITY) is not None
                for s in seed_sequences.values()
            )
        ]
    if rule != "cluster":
        raise ValueError(f"unknown target rule {rule!r}")
    known = dict(clusters or {})
    for i in truth.instances:
        if i.gene_cluster:
            known.setdefault(i.gene_id, i.gene_cluster)
    missing = sorted(s for s in seeds if s not in known)
    if missing:
        raise ValueError(f"no PanRes gene cluster known for seed(s) {missing}; pass clusters=")
    seed_clusters = {known[s] for s in seeds}
    return [i for i in in_db if (i.gene_cluster or known.get(i.gene_id)) in seed_clusters]


def evaluate_contigs(
    contigs: Mapping[str, str],
    truth: Truth,
    targets: list[Instance] | None = None,
    coverage_floor: float = COVERAGE_FLOOR,
) -> SampleEvaluation:
    """Assess every contig and summarise per target instance (default targets: every PanRes instance)."""
    targets = target_instances(truth) if targets is None else targets
    assessed = [a for name, seq in contigs.items() for a in assess_contig_all(name, seq, truth, targets)]
    results: dict[str, InstanceResult] = {}
    for inst in targets:
        cov = truth.replicons[inst.replicon].coverage
        results[inst.id] = InstanceResult(inst.id, recoverable=cov is None or cov >= coverage_floor)
    for c in assessed:
        if c.instance is None or c.hit is None:
            continue
        r = results[c.instance]
        r.candidate = True
        r.recovered |= c.recovered
        up = c.up.correct if c.up else 0
        down = c.down.correct if c.down else 0
        if up + down > r.correct_up + r.correct_down:
            r.correct_up, r.correct_down, r.best_contig = up, down, c.contig
        elif r.best_contig is None:
            r.best_contig = c.contig
    return SampleEvaluation(assessed, results, context_groups(truth))


# --- recruitment ------------------------------------------------------------------


def circular_distance(a0: int, a1: int, b0: int, b1: int, length: int, circular: bool) -> int:
    """Distance between two 1-based inclusive intervals (0 if they overlap); intervals may wrap if circular."""

    def gap(x0: int, x1: int, y0: int, y1: int) -> int:
        return max(0, max(x0, y0) - min(x1, y1))

    if not circular:
        return gap(a0, a1, b0, b1)
    return min(gap(a0 + s, a1 + s, b0, b1) for s in (-length, 0, length))


@dataclass(frozen=True)
class RecruitmentScore:
    window_bp: int
    positives: int  # reads originating within the window of a target instance
    recruited: int
    true_positives: int

    @property
    def precision(self) -> float | None:
        return self.true_positives / self.recruited if self.recruited else None

    @property
    def recall(self) -> float | None:
        return self.true_positives / self.positives if self.positives else None


def recruitment_scores(
    recruited: Iterable[str],
    origins: Mapping[str, list[ReadOrigin]],
    truth: Truth,
    windows: Iterable[int] = RECRUITMENT_WINDOWS,
    targets: list[Instance] | None = None,
) -> list[RecruitmentScore]:
    """Precision/recall of recruited read names; a positive read lies within W bp of a target ARG instance.

    Read names shared by both mates (SRA style) count as one recruited name
    that is positive if either origin is.
    """
    targets = target_instances(truth) if targets is None else targets
    recruited_set = set(recruited)

    def min_dist(o: ReadOrigin) -> int:
        rep = truth.replicons[o.replicon]
        return min(
            (
                circular_distance(o.start, o.end, t.start, t.end, len(rep.sequence), rep.circular)
                for t in targets
                if t.replicon == o.replicon
            ),
            default=10**12,
        )

    dist = {name: min(min_dist(o) for o in ors) for name, ors in origins.items()}
    out = []
    for w in windows:
        positives = {n for n, d in dist.items() if d <= w}
        rec = recruited_set & set(dist)
        out.append(RecruitmentScore(w, len(positives), len(rec), len(rec & positives)))
    return out


FRONTIER_MAX_GAP_BP = 500  # recruited reads closer than this (about one insert) continue the frontier


def recruitment_frontier(
    recruited: Iterable[str],
    origins: Mapping[str, list[ReadOrigin]],
    truth: Truth,
    targets: list[Instance],
    max_gap: int = FRONTIER_MAX_GAP_BP,
) -> dict[tuple[str, str], int]:
    """How far recruited reads reach into each target instance's genuine flanks (bp beyond the gene end).

    Per instance and side ("up" = before the gene's 5' end, "down" = after its 3' end, gene orientation):
    starting at the gene end, the outermost true position reached by a chain of recruited reads in which
    consecutive reads are at most `max_gap` bp apart. Reads elsewhere (another replicon, or beyond a larger
    gap, e.g. a repeat copy) do not extend it. Circular replicons wrap; a side is capped at half the
    replicon so that the two sides of a small plasmid are not counted twice.
    """
    recruited_set = set(recruited)
    reads = [o for n in recruited_set for o in origins.get(n, [])]
    out: dict[tuple[str, str], int] = {}
    for inst in targets:
        rep = truth.replicons[inst.replicon]
        length = len(rep.sequence)
        cap = length // 2 if rep.circular else length
        mine = [o for o in reads if o.replicon == inst.replicon]
        for direction in ("right", "left"):
            spans = []
            for o in mine:
                if direction == "right":  # distance beyond inst.end, increasing coordinates
                    d0, d1 = o.start - inst.end, o.end - inst.end
                else:  # distance beyond inst.start, decreasing coordinates
                    d0, d1 = inst.start - o.end, inst.start - o.start
                if rep.circular:  # bring the read start into [-L/2, L/2) relative to the gene end
                    width = d1 - d0
                    d0 = (d0 + length // 2) % length - length // 2
                    d1 = d0 + width
                spans.append((max(d0, 0), min(d1, cap)))
            frontier = 0
            for d0, d1 in sorted(x for x in spans if x[1] > 0 and x[0] <= cap):
                if d0 > frontier + max_gap:
                    break
                frontier = max(frontier, d1)
            side = (
                ("down" if direction == "right" else "up")
                if inst.strand == "+"
                else ("up" if direction == "right" else "down")
            )
            out[(inst.id, side)] = frontier
    return out


def feature_recruitment(
    recruited: Iterable[str], origins: Mapping[str, list[ReadOrigin]], truth: Truth, feature: str = "paralog"
) -> dict[str, int]:
    """Recruited reads overlapping annotated features (e.g. paralogous regions), and non-database homolog genes."""
    recruited_set = set(recruited)
    regions = [(f.replicon, f.start, f.end) for f in truth.features if f.feature == feature]
    homologs = [(i.replicon, i.start, i.end) for i in truth.instances if not i.in_database]

    def hits(name: str, ivs: list[tuple[str, int, int]]) -> bool:
        return any(o.replicon == r and o.start <= e and o.end >= s for o in origins.get(name, []) for r, s, e in ivs)

    return {
        f"{feature}_reads": sum(1 for n in origins if hits(n, regions)),
        f"{feature}_recruited": sum(1 for n in recruited_set if hits(n, regions)),
        "homolog_gene_reads": sum(1 for n in origins if hits(n, homologs)),
        "homolog_gene_recruited": sum(1 for n in recruited_set if hits(n, homologs)),
    }
