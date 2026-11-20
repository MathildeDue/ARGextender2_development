"""Run configuration (plan §11). Defaults are the legacy values (D12); every value is recorded in the manifest."""

from __future__ import annotations

from pathlib import Path
from typing import Any

from pydantic import BaseModel, ConfigDict, Field, field_validator, model_validator

from argextender.assemble.spades import LEGACY_SPADES_FLAGS
from argextender.graph.bandage import DEFAULT_FILTERS, FILTER_FLAGS
from argextender.graph.graph_selection import CONTIG_END_BP
from argextender.recruit.kma import INDEX_FLAGS, RECRUIT_FLAGS, SELECT_FLAGS
from argextender.schedule import SCHEDULES, Schedule
from argextender.stop import STOP_RULES

# Tool versions for ARGextender 2.0 (plan D7, D44).
DEV_VERSIONS = {"kma": "1.6.18", "spades.py": "3.15.5"}

# Graph settings retired by D56 (graph targets are always Bandage anchors + whole components), with the
# value that matches what the current code does; a checkpoint holding another value cannot be resumed.
RETIRED_GRAPH_SETTINGS = {
    "graph_policy": "component",
    "graph_depth": 1,
    "graph_min_length": 0,
    "graph_anchor_rule": "bandage-reduce",
}


def graph_anchor_rule(config: dict[str, Any]) -> str | None:
    """The graph-anchor rule a recorded run used (None for scaffold targets): the setting if recorded;
    otherwise bandage-reduce for D56 runs (they record bandage_filters) and the D49 rule before D54."""
    if config.get("target_source", "scaffolds") == "scaffolds":
        return None
    if "graph_anchor_rule" in config:
        return str(config["graph_anchor_rule"])
    return "bandage-reduce" if "bandage_filters" in config else "seed-consistent"


def upgrade_config(config: dict[str, Any]) -> dict[str, Any]:
    """A checkpoint's config without the retired graph settings (D56), if the run means the same thing now.

    Scaffold-target runs never used them; graph runs must have used whole components with Bandage anchors.
    """
    out = {k: v for k, v in config.items() if k not in RETIRED_GRAPH_SETTINGS}
    out.setdefault("contig_end_bp", CONTIG_END_BP)  # checkpoints from before the setting: its default
    out.setdefault("select_from", "scaffolds")  # checkpoints from before D58 all selected from scaffolds.fasta
    out.setdefault("trusted_contigs", False)  # checkpoints from before D59: schedule B without trusted contigs
    if out.get("target_source", "scaffolds") == "scaffolds":
        return out
    changed = [k for k, v in RETIRED_GRAPH_SETTINGS.items() if k in config and config[k] != v]
    if changed:
        raise ValueError(
            "this run used retired graph settings ("
            + ", ".join(f"{k}={config[k]!r}" for k in changed)
            + "); resume it with commit 920a47c or earlier"
        )
    return out


class RunConfig(BaseModel):
    model_config = ConfigDict(extra="forbid", frozen=True)

    profile: str = "compat"
    schedule: str = "A"
    reads_1: Path
    reads_2: Path
    singletons: Path | None = None
    targets: Path | None = Field(
        None, description="initial target FASTA; in compat also the selection database (as targetAsm.pl)"
    )
    mapstat: Path | None = Field(
        None, description="ARGprofiler's unfiltered <sample>.mapstat: every listed PanRes gene is a seed (D2, D52)"
    )
    panres: Path | None = Field(None, description="PanRes FASTA holding the detected references (D2)")
    annotation_db: Path | None = Field(
        None,
        description="complete database the final contigs are annotated against for .frag(_raw).gz (D34); "
        "default: PanRes when seeds come from the mapstat, otherwise the selection run's files (as Perl)",
    )
    out_prefix: Path
    tool_prefix: Path | None = Field(None, description="environment whose bin/ supplies kma and spades.py")
    expected_versions: dict[str, str] = Field(default_factory=lambda: dict(DEV_VERSIONS))
    stop_rule: str = "legacy-corrected"
    max_loop_rounds: int | None = 25  # legacy iter = 25 (ARGprofiler); None = no limit
    threads: int = 1
    kma_index_flags: tuple[str, ...] = INDEX_FLAGS
    kma_recruit_flags: tuple[str, ...] = RECRUIT_FLAGS
    recruit_kmer_size: int | None = Field(
        None,
        description="experimental: k-mer size of the round targets' recruitment index (kma index -k); "
        "None = the legacy index flags (-m 14, k 16). The selection database is not affected",
    )
    recruit_skip_alignment: bool = Field(
        False,
        description="experimental: recruit by KMA's k-mer mapping only (kma -sasm, no read alignment, so -mrc "
        "and the relative-score filter do not apply); needs fixed-rounds",
    )
    kma_select_flags: tuple[str, ...] = SELECT_FLAGS
    spades_flags: tuple[str, ...] = LEGACY_SPADES_FLAGS
    keep_round_files: bool = True
    target_source: str = Field(
        "scaffolds",
        description="next-round targets: scaffolds (legacy selection, compat) or, profile msg, every connected "
        "component of the strain-graph / final-graph holding a Bandage anchor (D56)",
    )
    bandage_prefix: Path | None = Field(
        None, description="graph targets: environment whose bin/ supplies Bandage, blastn and makeblastdb"
    )
    bandage_filters: dict[str, float] | None = Field(
        None,
        description="graph targets: Bandage BLAST hit filters (identity %, alignment_length bp, query_coverage %, "
        "evalue, bitscore); None = the default filters (D55: identity >= 90, alignment_length >= 100); "
        "{} = no filter (every hit, Bandage's own default)",
    )
    assemble_every: int | None = Field(None, description="schedule B: assemble after every N-th recruitment round")
    contig_end_bp: int = Field(
        CONTIG_END_BP,
        description="schedule T: bases recruited to at each end of the previous round's selected contigs; "
        "0 = the whole contigs (A's recruitment, still with the contigs as SPAdes trusted contigs)",
    )
    select_from: str | None = Field(
        None,
        description="SPAdes output the selection runs on: 'scaffolds' (targetAsm.pl; schedules A, B, C) or "
        "'contigs' (schedule T, D58; schedule B with trusted_contigs, D59); None = the schedule's choice",
    )
    trusted_contigs: bool = Field(
        False,
        description="schedule B: the previous assembly's selected contigs go to SPAdes as --trusted-contigs "
        "(D59; schedule T always uses them)",
    )
    read_store: str = Field(
        "stream",
        description="input reads: 'stream' (default; only paths and counts held, records read from the files when "
        "needed, as targetAsm.pl does; validated on CAMI sample_4, jobs 182096/182097) or 'memory' (all records "
        "held, the M3 implementation, kept for comparison)",
    )

    @field_validator("profile")
    @classmethod
    def _profile(cls, v: str) -> str:
        if v not in ("compat", "msg"):
            raise ValueError("profile must be compat or msg (experimental graph targets, M-sg)")
        return v

    @field_validator("schedule")
    @classmethod
    def _schedule(cls, v: str) -> str:
        if v not in SCHEDULES:
            raise ValueError(f"schedule must be one of {SCHEDULES}")
        return v

    @field_validator("read_store")
    @classmethod
    def _read_store(cls, v: str) -> str:
        if v not in ("memory", "stream"):
            raise ValueError("read_store must be memory or stream")
        return v

    @field_validator("stop_rule")
    @classmethod
    def _stop_rule(cls, v: str) -> str:
        if v not in STOP_RULES:
            raise ValueError(f"stop_rule must be one of {STOP_RULES}")
        return v

    @field_validator("threads")
    @classmethod
    def _threads(cls, v: int) -> int:
        if v < 1:
            raise ValueError("threads must be >= 1")
        return v

    @model_validator(mode="after")
    def _target_source(self) -> RunConfig:
        if self.target_source not in ("scaffolds", "strain-graph", "final-graph"):
            raise ValueError("target_source must be scaffolds, strain-graph or final-graph")
        if self.profile == "compat" and self.target_source != "scaffolds":
            raise ValueError("graph targets need --profile msg; compat keeps the legacy scaffold targets")
        if self.profile == "msg" and self.target_source == "scaffolds" and self.schedule != "C":
            raise ValueError("profile msg needs --target-source strain-graph or final-graph")
        if self.schedule == "C" and self.target_source != "scaffolds":
            raise ValueError("schedule C builds no intermediate targets; leave --target-source at scaffolds")
        if self.schedule == "T" and self.target_source != "scaffolds":
            raise ValueError("schedule T recruits to the ends of the selected scaffolds; use --profile compat")
        f = self.bandage_filter_values
        unknown = sorted(set(f) - set(FILTER_FLAGS))
        if unknown:
            raise ValueError(f"unknown Bandage filter(s) {', '.join(unknown)}; choose from {', '.join(FILTER_FLAGS)}")
        if any(not 0 <= f[k] <= 100 for k in ("identity", "query_coverage") if k in f):
            raise ValueError("Bandage identity and query_coverage filters must be between 0 and 100")
        if f.get("alignment_length", 1) < 1 or f.get("evalue", 1) <= 0 or f.get("bitscore", 0) < 0:
            raise ValueError("Bandage filters: alignment_length >= 1, evalue > 0, bitscore >= 0")
        return self

    @model_validator(mode="after")
    def _recruitment(self) -> RunConfig:
        if self.recruit_kmer_size is not None and not 16 <= self.recruit_kmer_size <= 31:
            raise ValueError("recruit_kmer_size must be between 16 and 31")
        if self.recruit_skip_alignment and self.stop_rule != "fixed-rounds":
            # readCountAln counts aligned reads: without alignment the saturation stop has no meaning
            raise ValueError("recruit_skip_alignment needs --stop-rule fixed-rounds")
        return self

    @property
    def target_index_flags(self) -> tuple[str, ...] | None:
        return None if self.recruit_kmer_size is None else ("-k", str(self.recruit_kmer_size))

    @property
    def recruit_flags(self) -> tuple[str, ...]:
        return (*self.kma_recruit_flags, "-sasm") if self.recruit_skip_alignment else self.kma_recruit_flags

    @model_validator(mode="before")
    @classmethod
    def _select_from_default(cls, data: Any) -> Any:
        # D58/D59: schedule T and schedule B with trusted contigs select from contigs.fasta, every other
        # schedule from scaffolds.fasta (as targetAsm.pl)
        if isinstance(data, dict) and data.get("select_from") is None:
            trusted = data.get("schedule", "A") == "T" or bool(data.get("trusted_contigs"))
            data = {**data, "select_from": "contigs" if trusted else "scaffolds"}
        return data

    @model_validator(mode="after")
    def _inputs(self) -> RunConfig:
        if (self.targets is None) == (self.mapstat is None):
            raise ValueError("give either targets or mapstat (with panres)")
        if self.mapstat is not None and self.panres is None:
            raise ValueError("mapstat needs panres (the FASTA holding the detected references)")
        return self

    @property
    def bandage_filter_values(self) -> dict[str, float]:
        """The Bandage hit filters in effect (the D55 defaults unless given)."""
        return dict(DEFAULT_FILTERS) if self.bandage_filters is None else dict(self.bandage_filters)

    @property
    def uses_bandage(self) -> bool:
        return self.profile == "msg" and self.target_source != "scaffolds"

    @property
    def final_annotation_db(self) -> Path | None:
        if self.annotation_db is not None:
            return self.annotation_db
        return self.panres if self.mapstat is not None else None

    @model_validator(mode="after")
    def _rounds(self) -> RunConfig:
        if self.max_loop_rounds is not None and self.max_loop_rounds < 0:
            raise ValueError("max_loop_rounds must be >= 0 (None = no limit)")
        if self.stop_rule == "fixed-rounds" and self.max_loop_rounds is None:
            raise ValueError("fixed-rounds needs max_loop_rounds")
        if self.schedule in ("B", "C", "T") and self.stop_rule != "fixed-rounds":
            # T: the contig ends keep the targets' size flat, so readCountAln no longer measures growth
            raise ValueError("schedules B, C and T use the fixed-rounds stop rule (plan 08 §2)")
        if (self.schedule == "B") != (self.assemble_every is not None):
            raise ValueError("assemble_every is required for schedule B and only applies to B")
        if self.assemble_every is not None and self.assemble_every < 1:
            raise ValueError("assemble_every must be >= 1")
        if self.contig_end_bp < 0:
            raise ValueError("contig_end_bp must be >= 0 (0 = the whole contigs)")
        if self.schedule != "T" and self.contig_end_bp != CONTIG_END_BP:
            raise ValueError("contig_end_bp only applies to schedule T")
        if self.select_from not in ("scaffolds", "contigs"):
            raise ValueError("select_from must be 'scaffolds' or 'contigs'")
        if self.trusted_contigs and self.schedule != "B":
            raise ValueError("trusted_contigs applies to schedule B (schedule T always uses trusted contigs)")
        if self.select_from != "scaffolds" and not (self.schedule == "T" or self.trusted_contigs):
            raise ValueError("selection from contigs.fasta only applies to schedule T and B with trusted contigs")
        return self

    @property
    def total_rounds(self) -> int | None:
        """Recruitment rounds in A/B/C numbering (1..total): internal round 0 plus the loop rounds."""
        return None if self.max_loop_rounds is None else self.max_loop_rounds + 1

    @property
    def schedule_plan(self) -> Schedule | None:
        if self.total_rounds is None:
            return None
        return Schedule(self.schedule, self.total_rounds, self.assemble_every)

    @property
    def work_dir(self) -> Path:
        return self.out_prefix.parent / f"{self.out_prefix.name}.argx_work"
