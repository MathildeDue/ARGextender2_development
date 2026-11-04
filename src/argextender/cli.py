"""Command-line interface."""

from __future__ import annotations

import sys
from pathlib import Path
from typing import Any

import click
from pydantic import ValidationError

from argextender import __version__
from argextender.config import RunConfig
from argextender.errors import ArgExtenderError
from argextender.legacy.harness import ALL_SCRIPTS, BASELINE_VERSIONS, ENV_PREFIX_VAR, LegacyRun, run_legacy


@click.group()
@click.version_option(__version__, prog_name="argextender")
def cli() -> None:
    """ARGextender 2.0."""


@cli.group()
def legacy() -> None:
    """Run the vendored Perl ARGextender baseline."""


@legacy.command("run")
@click.option(
    "--script",
    type=click.Choice(sorted(ALL_SCRIPTS)),
    default="human_microbiome",
    show_default=True,
    help="Vendored baseline script, or a separately named comparator (human_microbiome_stopfix: stopping-corrected; "
    "human_microbiome_fixed_rounds: no saturation stop, exactly 1 + iter rounds).",
)
@click.option(
    "--iter", "iterations", type=int, required=True, help="Legacy iter argument (-1 = unlimited; pipeline: 25)."
)
@click.option("--threads", type=int, default=1, show_default=True)
@click.option("--db", type=click.Path(exists=True, dir_okay=False, path_type=Path), required=True)
@click.option("--reads-1", type=click.Path(exists=True, dir_okay=False, path_type=Path), required=True)
@click.option("--reads-2", type=click.Path(exists=True, dir_okay=False, path_type=Path))
@click.option("--singletons", type=click.Path(exists=True, dir_okay=False, path_type=Path))
@click.option("--out-prefix", type=click.Path(path_type=Path), required=True)
@click.option(
    "--work-dir",
    type=click.Path(path_type=Path),
    help="Fresh directory for the run (default: <out-prefix>.legacy_work).",
)
@click.option(
    "--env-prefix",
    type=click.Path(exists=True, file_okay=False, path_type=Path),
    envvar=ENV_PREFIX_VAR,
    required=True,
    help=f"Conda environment whose bin/ supplies perl, kma and spades.py (or ${ENV_PREFIX_VAR}); "
    "normally argextender-baseline.",
)
@click.option("--expect-kma", default=BASELINE_VERSIONS["kma"], show_default=True, help="Required KMA version.")
@click.option(
    "--expect-spades", default=BASELINE_VERSIONS["spades.py"], show_default=True, help="Required SPAdes version."
)
@click.option(
    "--instrumented", is_flag=True, help="Keep every iteration's intermediates and write <out-prefix>.rounds.tsv."
)
def legacy_run(
    script: str,
    iterations: int,
    threads: int,
    db: Path,
    reads_1: Path,
    reads_2: Path | None,
    singletons: Path | None,
    out_prefix: Path,
    work_dir: Path | None,
    env_prefix: Path,
    expect_kma: str,
    expect_spades: str,
    instrumented: bool,
) -> None:
    """Run targetAsm.pl unmodified (or instrumented) in an isolated work directory.

    The tools come only from --env-prefix and must match the expected versions
    (default: the baseline pins). For the KMA-version control, run with the
    development environment and --expect-kma 1.6.18.
    """
    if singletons is not None and reads_2 is None:
        raise click.UsageError("--singletons requires --reads-2 (the legacy script orders reads as 1, 2, s)")
    reads = [p for p in (reads_1, reads_2, singletons) if p is not None]
    manifest = run_legacy(
        LegacyRun(
            script=script,
            iterations=iterations,
            threads=threads,
            db=db,
            reads=reads,
            out_prefix=out_prefix,
            env_prefix=env_prefix,
            expected_versions={"kma": expect_kma, "spades.py": expect_spades},
            instrumented=instrumented,
            work_dir=work_dir,
        )
    )
    click.echo(
        f"Legacy run finished in {manifest['resources']['wall_seconds']} s; manifest: {out_prefix}.run_manifest.json"
    )


def input_options(f: Any) -> Any:
    """Options shared by `run` and `validate-inputs`."""
    path = click.Path(exists=True, dir_okay=False, path_type=Path)
    for option in reversed(
        [
            click.option("--reads-1", type=path, required=True),
            click.option("--reads-2", type=path, required=True),
            click.option("--singletons", type=path),
            click.option(
                "--targets", type=path, help="Initial target FASTA (also the selection database, as in targetAsm.pl)."
            ),
            click.option(
                "--mapstat",
                type=path,
                help="ARGprofiler's unfiltered <sample>.mapstat: every listed PanRes gene is a seed (D52).",
            ),
            click.option("--panres", type=path, help="PanRes FASTA holding the listed references (with --mapstat)."),
            click.option(
                "--annotation-db",
                type=path,
                help="Complete database for the final .frag(_raw).gz (D34; default: --panres with --mapstat).",
            ),
        ]
    ):
        f = option(f)
    return f


def make_config(**kw: Any) -> RunConfig:
    try:
        return RunConfig(**kw)
    except ValidationError as exc:
        raise click.UsageError("; ".join(e["msg"].removeprefix("Value error, ") for e in exc.errors())) from None


@cli.command("run")
@input_options
@click.option("--out-prefix", type=click.Path(path_type=Path), required=True)
@click.option(
    "--tool-prefix",
    type=click.Path(exists=True, file_okay=False, path_type=Path),
    help="Environment whose bin/ supplies kma and spades.py (default: PATH).",
)
@click.option(
    "--profile",
    type=click.Choice(["compat", "msg"]),
    default="compat",
    show_default=True,
    help="compat: legacy scaffold targets; msg: experimental graph targets (M-sg).",
)
@click.option(
    "--target-source",
    type=click.Choice(["scaffolds", "strain-graph", "final-graph"]),
    default="scaffolds",
    show_default=True,
    help="Next-round targets (graph sources need --profile msg).",
)
@click.option(
    "--graph-policy",
    type=click.Choice(["component", "one-link"]),
    default="component",
    show_default=True,
    help="msg: whole ARG-connected components (default) or ARG segments + neighbours within --graph-depth links.",
)
@click.option(
    "--graph-anchor-rule",
    type=click.Choice(["bandage-reduce", "legacy-match", "seed-consistent"]),
    default="bandage-reduce",
    show_default=True,
    help="msg: graph anchors by a filtered BLAST hit in Bandage reduce (default, D54/D55), by targetAsm.pl's "
    "KMA selection + matchAsm (D50) or by substitution identity >= 0.97 (D49, comparison).",
)
@click.option(
    "--bandage-prefix",
    type=click.Path(exists=True, file_okay=False, path_type=Path),
    help="bandage-reduce: environment whose bin/ supplies Bandage, blastn and makeblastdb (default: PATH).",
)
@click.option(
    "--bandage-min-identity",
    type=float,
    help="bandage-reduce: minimum BLAST hit identity (%). Giving any Bandage filter replaces the defaults "
    "(identity 90, alignment 100).",
)
@click.option("--bandage-min-alignment", type=int, help="bandage-reduce: minimum BLAST alignment length (bp).")
@click.option(
    "--bandage-min-query-coverage", type=float, help="bandage-reduce: minimum seed coverage by one BLAST hit (%)."
)
@click.option("--bandage-max-evalue", type=float, help="bandage-reduce: maximum BLAST e-value.")
@click.option("--bandage-min-bitscore", type=float, help="bandage-reduce: minimum BLAST bit score.")
@click.option("--bandage-no-filters", is_flag=True, help="bandage-reduce: no hit filter (every BLAST hit).")
@click.option("--graph-depth", type=int, default=1, show_default=True, help="Links from ARG segments (one-link).")
@click.option("--graph-min-length", type=int, default=0, show_default=True, help="Minimum neighbour length (msg).")
@click.option(
    "--schedule",
    type=click.Choice(["A", "B", "C"]),
    default="A",
    show_default=True,
    help="A: assemble after every round; B: every --assemble-every rounds and at the end; C: only at the end.",
)
@click.option("--assemble-every", type=int, default=None, help="Schedule B: assemble after every N-th round.")
@click.option(
    "--read-store",
    type=click.Choice(["stream", "memory"]),
    default="stream",
    show_default=True,
    help="Input reads streamed from the files when needed (default, low memory), or held in memory.",
)
@click.option(
    "--stop-rule",
    type=click.Choice(["legacy-corrected", "fixed-rounds"]),
    default="legacy-corrected",
    show_default=True,
)
@click.option(
    "--max-rounds",
    "max_rounds",
    type=int,
    default=25,
    show_default=True,
    help="Loop rounds after round 0 (legacy iter); -1 = no limit (legacy-corrected only).",
)
@click.option(
    "--total-rounds",
    type=int,
    default=None,
    help="A/B/C numbering: recruitment rounds 1..N in total, including the seed round "
    "(= --max-rounds N-1); overrides --max-rounds.",
)
@click.option("--threads", type=int, default=1, show_default=True)
@click.option(
    "--recruit-kmer-size",
    type=int,
    help="Experimental: k-mer size of the round targets' recruitment index (16-31; default: legacy -m 14, k 16).",
)
@click.option(
    "--recruit-skip-alignment",
    is_flag=True,
    help="Experimental: recruit by KMA k-mer mapping only (kma -sasm, no read alignment); needs fixed-rounds.",
)
@click.option("--expect-kma", default="1.6.18", show_default=True)
@click.option("--expect-spades", default="3.15.5", show_default=True)
def run(
    out_prefix: Path,
    tool_prefix: Path | None,
    profile: str,
    target_source: str,
    graph_policy: str,
    graph_anchor_rule: str,
    bandage_prefix: Path | None,
    bandage_min_identity: float | None,
    bandage_min_alignment: int | None,
    bandage_min_query_coverage: float | None,
    bandage_max_evalue: float | None,
    bandage_min_bitscore: float | None,
    bandage_no_filters: bool,
    graph_depth: int,
    graph_min_length: int,
    schedule: str,
    assemble_every: int | None,
    read_store: str,
    stop_rule: str,
    max_rounds: int,
    total_rounds: int | None,
    threads: int,
    recruit_kmer_size: int | None,
    recruit_skip_alignment: bool,
    expect_kma: str,
    expect_spades: str,
    **inputs: Any,
) -> None:
    """Run ARGextender 2.0 (M3: profile compat, schedule A, legacy scaffold targets)."""
    from argextender.orchestrator import run_workflow

    filters = {
        "identity": bandage_min_identity,
        "alignment_length": bandage_min_alignment,
        "query_coverage": bandage_min_query_coverage,
        "evalue": bandage_max_evalue,
        "bitscore": bandage_min_bitscore,
    }
    given = {k: v for k, v in filters.items() if v is not None}
    if bandage_no_filters and given:
        raise click.UsageError("--bandage-no-filters cannot be combined with Bandage filter options")
    bandage_filters = {} if bandage_no_filters else (given or None)
    config = make_config(
        **inputs,
        profile=profile,
        target_source=target_source,
        graph_policy=graph_policy,
        graph_anchor_rule=graph_anchor_rule,
        bandage_prefix=bandage_prefix,
        bandage_filters=bandage_filters,
        graph_depth=graph_depth,
        graph_min_length=graph_min_length,
        schedule=schedule,
        assemble_every=assemble_every,
        read_store=read_store,
        out_prefix=out_prefix,
        tool_prefix=tool_prefix,
        expected_versions={"kma": expect_kma, "spades.py": expect_spades},
        stop_rule=stop_rule,
        max_loop_rounds=(total_rounds - 1) if total_rounds is not None else (None if max_rounds < 0 else max_rounds),
        threads=threads,
        recruit_kmer_size=recruit_kmer_size,
        recruit_skip_alignment=recruit_skip_alignment,
    )
    manifest = run_workflow(config, sys.argv)
    click.echo(
        f"Finished: {manifest['rounds']} rounds, stopped by {manifest['stopped_by']}; "
        f"manifest: {out_prefix}.run_manifest.json"
    )


@cli.command("resume")
@click.option(
    "--work-dir",
    type=click.Path(exists=True, file_okay=False, path_type=Path),
    required=True,
    help="The interrupted run's work directory (<out-prefix>.argx_work).",
)
@click.option("--allow-code-change", is_flag=True, help="Resume although the ARGextender code changed (recorded).")
def resume(work_dir: Path, allow_code_change: bool) -> None:
    """Resume an interrupted run from its last completed round (same configuration, tools and inputs)."""
    from argextender.orchestrator import resume_workflow

    manifest = resume_workflow(work_dir, sys.argv, allow_code_change)
    click.echo(f"Finished after resume: {manifest['rounds']} rounds, stopped by {manifest['stopped_by']}")


@cli.command("validate-inputs")
@input_options
@click.option("--tool-prefix", type=click.Path(exists=True, file_okay=False, path_type=Path))
@click.option("--check-tools/--no-check-tools", default=True, show_default=True)
@click.option("--expect-kma", default="1.6.18", show_default=True)
@click.option("--expect-spades", default="3.15.5", show_default=True)
def validate_inputs(
    tool_prefix: Path | None, check_tools: bool, expect_kma: str, expect_spades: str, **inputs: Any
) -> None:
    """Check reads (pairing, format), seeds and tools without running anything; print a JSON summary."""
    import json

    from argextender.orchestrator import Workflow, resolve_tools
    from argextender.readstore import StreamStore

    config = make_config(**inputs, out_prefix=Path("validate"), tool_prefix=tool_prefix)
    reads, _ = StreamStore.prepare(config.reads_1, config.reads_2, config.singletons, None)  # streaming check
    seeds = Workflow(config).resolve_seeds()
    summary: dict[str, Any] = {
        "pairs": reads.pairs,
        "singletons": reads.singletons,
        "seeds": [h.split()[0] for h, _ in seeds],
        "mate_naming": "slash" if reads.first_name().endswith("/1") else "shared first token",
    }
    if check_tools:
        tools = resolve_tools(tool_prefix, {"kma": expect_kma, "spades.py": expect_spades})
        summary["tools"] = {n: t["version"] for n, t in tools.items()}
    click.echo(json.dumps(summary, indent=2))


def main() -> None:
    try:
        cli(standalone_mode=False)
    except click.exceptions.Abort:
        sys.exit(1)
    except click.ClickException as exc:
        exc.show()
        sys.exit(exc.exit_code)
    except ArgExtenderError as exc:
        click.echo(f"Error: {exc}", err=True)
        sys.exit(exc.exit_code)
