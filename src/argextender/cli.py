"""Command-line interface."""

from __future__ import annotations

import sys
from pathlib import Path

import click

from argextender import __version__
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
    help="Vendored baseline script, or a separately named comparator (human_microbiome_stopfix: stopping-corrected).",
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


@cli.command("run")
@click.option("--reads-1", type=click.Path(exists=True, dir_okay=False, path_type=Path), required=True)
@click.option("--reads-2", type=click.Path(exists=True, dir_okay=False, path_type=Path), required=True)
@click.option("--singletons", type=click.Path(exists=True, dir_okay=False, path_type=Path))
@click.option(
    "--targets",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
    required=True,
    help="Initial target FASTA; in compat also the selection database, as in targetAsm.pl.",
)
@click.option("--out-prefix", type=click.Path(path_type=Path), required=True)
@click.option(
    "--tool-prefix",
    type=click.Path(exists=True, file_okay=False, path_type=Path),
    help="Environment whose bin/ supplies kma and spades.py (default: PATH).",
)
@click.option("--profile", type=click.Choice(["compat"]), default="compat", show_default=True)
@click.option("--schedule", type=click.Choice(["A"]), default="A", show_default=True)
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
@click.option("--threads", type=int, default=1, show_default=True)
@click.option("--expect-kma", default="1.6.18", show_default=True)
@click.option("--expect-spades", default="3.15.5", show_default=True)
def run(
    reads_1: Path,
    reads_2: Path,
    singletons: Path | None,
    targets: Path,
    out_prefix: Path,
    tool_prefix: Path | None,
    profile: str,
    schedule: str,
    stop_rule: str,
    max_rounds: int,
    threads: int,
    expect_kma: str,
    expect_spades: str,
) -> None:
    """Run ARGextender 2.0 (M3: profile compat, schedule A, legacy scaffold targets)."""
    from argextender.config import RunConfig
    from argextender.orchestrator import run_workflow

    config = RunConfig(
        profile=profile,
        schedule=schedule,
        reads_1=reads_1,
        reads_2=reads_2,
        singletons=singletons,
        targets=targets,
        out_prefix=out_prefix,
        tool_prefix=tool_prefix,
        expected_versions={"kma": expect_kma, "spades.py": expect_spades},
        stop_rule=stop_rule,
        max_loop_rounds=None if max_rounds < 0 else max_rounds,
        threads=threads,
    )
    manifest = run_workflow(config, sys.argv)
    click.echo(
        f"Finished: {manifest['rounds']} rounds, stopped by {manifest['stopped_by']}; "
        f"manifest: {out_prefix}.run_manifest.json"
    )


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
