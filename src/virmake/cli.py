"""Virmake CLI

Commands operate on the run directory created by ``virmake prep``:

- ``prep <RUNDIR>``  create the run directory (samples table + config)
- ``envs <RUNDIR>``  prefetch the workflow's conda environments
- ``db   <RUNDIR>``  install missing databases and verify installed databases
- ``run  <RUNDIR>``  execute the workflow (local or SLURM)

Snakemake is invoked as an argument list (never ``shell=True``) with the
package-resolved Snakefile and the run directory as working directory.
"""

import pathlib
import shlex
import shutil
import subprocess
import sys
import time
from uuid import uuid4

import click
import yaml

from virmake import paths
from virmake.config import (
    default_db_dir,
    default_envs_dir,
    make_params,
    make_results_dirs,
    resolve_resource_dir,
    write_params,
    write_profiles,
    write_report_layout,
)
from virmake.samples import discover_samples, write_sample_sheet
from virmake.testdata import download_test_data

from . import __version__

DATABASE_TARGETS = {
    "refseq-viral-fasta": "verify_refseq",
    "virsorter2": "verify_vs2",
    "genomad": "verify_genomad",
    "checkv": "verify_checkv",
    "vcontact3": "verify_vcontact3",
    "dram": "DRAMv_db",
}
DATABASE_CHECK_FILES = {
    "refseq-viral-fasta": "refseq-viral-fasta.json",
    "virsorter2": "virsorter2.json",
    "genomad": "genomad.json",
    "checkv": "checkv.json",
    "vcontact3": "vcontact3.json",
}


def _snakemake_base(rundir: pathlib.Path) -> list[str]:
    """Common snakemake invocation prefix."""
    return [
        sys.executable,
        "-m",
        "snakemake",
        "--snakefile",
        str(paths.snakefile()),
        "--directory",
        str(rundir),
        "--configfile",
        str(rundir / "config" / "params.yaml"),
    ]


def _require_report_layout(rundir: pathlib.Path) -> pathlib.Path:
    """Require prepared report configuration without creating it implicitly."""
    layout = rundir / "config" / "report_layout.yml"
    if not layout.is_file():
        raise click.ClickException(
            f"{layout} is missing. Regenerate configuration with: "
            f"virmake prep {rundir} --force\n"
            "Supply the original input options when preparing again. "
            "--force overwrites configuration edits, report layout/assets, "
            "and samples.tsv; results/ is never touched."
        )
    return layout


def resolve_rundir(rundir: str | pathlib.Path) -> pathlib.Path:
    """Validate that ``rundir`` was prepared by ``virmake prep``."""
    rundir = pathlib.Path(rundir).expanduser().resolve()
    if not (rundir / "config" / "params.yaml").is_file():
        raise click.ClickException(
            f"{rundir} is not a prepared run directory (missing config/params.yaml).\n"
            f"Create one with: virmake prep {rundir}"
        )
    return rundir


def load_params(rundir: pathlib.Path) -> dict:
    """Load the run directory's params.yaml (minimal check; full validation is P5)."""
    path = rundir / "config" / "params.yaml"
    try:
        config = yaml.safe_load(path.read_text())
    except yaml.YAMLError as e:
        raise click.ClickException(f"could not parse {path}: {e}") from e
    if not isinstance(config, dict) or "path" not in config:
        raise click.ClickException(
            f"{path} does not look like a VirMake params file (missing 'path' section)."
        )
    return config


def _load_workflow_profile(rundir: pathlib.Path) -> dict:
    path = rundir / "config" / "config.yaml"
    if not path.is_file():
        raise click.ClickException(
            f"{path} is missing. Regenerate it with: virmake prep {rundir} --force"
        )
    profile = yaml.safe_load(path.read_text())
    if not isinstance(profile, dict):
        raise click.ClickException(f"{path} is not a valid profile file.")
    return profile


def _conda_prefix(rundir: pathlib.Path, assume_yes: bool) -> pathlib.Path:
    """The machine-level conda env prefix recorded for this run (plan D5).

    If the profile carries no prefix (hand-edited config), resolve one via
    the resource-dir flow and write it back to the profile.
    """
    profile = _load_workflow_profile(rundir)
    prefix = str(profile.get("conda-prefix") or "")
    if prefix:
        return pathlib.Path(prefix).expanduser()
    prefix = resolve_resource_dir(
        None,
        default=default_envs_dir(),
        description="conda environment",
        assume_yes=assume_yes,
    )
    profile["conda-prefix"] = str(prefix.expanduser().resolve())
    with open(rundir / "config" / "config.yaml", "w") as fh:
        yaml.safe_dump(profile, fh, sort_keys=False)
    return prefix


def _run_snakemake(cmd: list[str], description: str) -> float:
    """Run snakemake (list args); returns elapsed wall seconds."""
    click.echo(f"{description.capitalize()}: {shlex.join(cmd)}")
    start = time.perf_counter()
    proc = subprocess.run(cmd)
    elapsed = time.perf_counter() - start
    if proc.returncode != 0:
        raise click.ClickException(
            f"{description} failed with exit code {proc.returncode}"
        )
    return elapsed


def _confirm_remove(path: pathlib.Path, yes: bool) -> None:
    """Remove ``path`` after confirmation; recreate it empty (keeps perms visible)."""
    if not path.exists():
        click.echo(f"Nothing to remove: {path} does not exist.")
        return
    if not yes and not click.confirm(
        f"Delete {path} and ALL of its contents?\n"
        "This location is shared across runs on this machine.",
        default=False,
    ):
        raise click.Abort()
    click.echo(f"Removing {path}")
    shutil.rmtree(path)
    path.mkdir(parents=True, exist_ok=True)


def _preflight(rundir: pathlib.Path, params: dict, prefix: pathlib.Path) -> None:
    """Non-blocking sanity checks before handing off to snakemake (plan §3.2)."""
    samples = pathlib.Path(params["path"]["samples"])
    if not samples.is_file() or samples.stat().st_size == 0:
        raise click.ClickException(f"samples table missing or empty: {samples}")
    if len([ln for ln in samples.read_text().splitlines() if ln.strip()]) <= 1:
        click.echo(
            f"WARNING: {samples} appears to contain no samples (header only).",
            err=True,
        )
    if not prefix.is_dir() or not any(prefix.iterdir()):
        click.echo(
            f"WARNING: conda env prefix {prefix} is empty.\n"
            f"         Run `virmake envs {rundir}` to prefetch; environments are "
            "otherwise created lazily on first use.",
            err=True,
        )
    if sys.platform == "darwin":
        click.echo(
            "WARNING: macOS support is best-effort; some workflow environments "
            "may not be available.",
            err=True,
        )


# CLI


@click.group(context_settings=dict(help_option_names=["-h", "--help"]))
@click.version_option(version=__version__, prog_name="virmake")
def cli():
    """VirMake is a workflow for the analysis of viral metagenomes."""


@cli.command(
    "prep",
    short_help="Prepare a run directory (samples table + configuration).",
)
@click.argument(
    "rundir",
    type=click.Path(file_okay=False, path_type=pathlib.Path),
)
@click.option(
    "--reads",
    type=click.Path(exists=True, file_okay=False, path_type=pathlib.Path),
    help="Directory with paired-end raw reads "
    "({sample}_1/_2 or {sample}_R1/_R2, ending in .fastq[.gz]).",
)
@click.option(
    "--qc-reads",
    type=click.Path(exists=True, file_okay=False, path_type=pathlib.Path),
    help="Directory with preprocessed paired-end reads "
    "({sample}_1/_2 or {sample}_R1/_R2, ending in .fastq[.gz]); "
    "bypasses trimming.",
)
@click.option(
    "--contigs",
    type=click.Path(exists=True, file_okay=False, path_type=pathlib.Path),
    help="Directory with pre-assembled contigs ({sample}.fasta).",
)
@click.option(
    "--test-data",
    is_flag=True,
    default=False,
    help="Download the synthetic test dataset (Zenodo) into <RUNDIR>/test_data and use it as QC reads.",
)
@click.option(
    "--db-dir",
    type=click.Path(file_okay=False, path_type=pathlib.Path),
    help="Databases directory [default: per-user data dir, with confirmation].",
)
@click.option(
    "--envs-dir",
    type=click.Path(file_okay=False, path_type=pathlib.Path),
    help="Conda environment prefix [default: per-user data dir, with confirmation].",
)
@click.option(
    "--force",
    is_flag=True,
    default=False,
    help="Regenerate configuration (including the editable report layout) "
    "and samples.tsv in an existing run directory "
    "(results/ is never touched).",
)
@click.option(
    "-y",
    "--yes",
    is_flag=True,
    default=False,
    help="Accept default resource locations without confirmation.",
)
def prep(
    rundir,
    reads,
    qc_reads,
    contigs,
    test_data,
    db_dir,
    envs_dir,
    force,
    yes,
):
    """Prepare a run directory: samples.tsv, config, and results/."""
    rundir = rundir.expanduser()
    if test_data and (reads or qc_reads or contigs):
        raise click.ClickException(
            "--test-data cannot be combined with --reads/--qc-reads/--contigs."
        )
    if rundir.exists() and any(rundir.iterdir()) and not force:
        raise click.ClickException(
            f"{rundir} already exists and is not empty. Use --force to regenerate "
            "configuration (including config/report_layout.yml) and the "
            "samples table. Existing configuration edits will be overwritten; "
            "results/ is never touched."
        )

    # Resolve all full paths
    rundir = rundir.resolve()
    reads = reads.expanduser().resolve() if reads else reads
    qc_reads = qc_reads.expanduser().resolve() if qc_reads else qc_reads
    contigs = contigs.expanduser().resolve() if contigs else contigs
    db_dir = (
        resolve_resource_dir(
            db_dir,
            default=default_db_dir(),
            description="database",
            assume_yes=yes,
        )
        .expanduser()
        .resolve()
    )
    envs_dir = resolve_resource_dir(
        envs_dir,
        default=default_envs_dir(),
        description="conda environment",
        assume_yes=yes,
    ).resolve()

    # Create roots early so permission problems surface now, not mid-run.
    rundir.mkdir(parents=True, exist_ok=True)
    envs_dir.mkdir(parents=True, exist_ok=True)

    if test_data:
        click.echo("Downloading test data from Zenodo...")
        download_test_data(rundir / "test_data")
        qc_reads = rundir / "test_data"

    # Validate before replacing configuration or samples.tsv.
    try:
        samples = discover_samples(
            reads=str(reads) if reads else "",
            qc_reads=str(qc_reads) if qc_reads else "",
            contigs=str(contigs) if contigs else "",
        )
    except ValueError as e:
        raise click.ClickException(str(e)) from e

    # A forced preparation regenerates configuration for the same run.
    params_path = rundir / "config" / "params.yaml"
    run_id = None

    if params_path.is_file():
        existing_params = load_params(rundir)
        run_id = existing_params.get("run_id")
        if run_id is not None and (not isinstance(run_id, str) or not run_id.strip()):
            raise click.ClickException(
                f"{params_path}: run_id must be a non-empty string."
            )

    if run_id is None:
        run_id = str(uuid4())

    params = make_params(
        rundir,
        db_dir,
        reads=str(reads) if reads else "",
        contigs=str(contigs) if contigs else "",
    )
    params["run_id"] = run_id

    write_params(rundir, params)
    write_profiles(rundir, envs_dir)
    write_report_layout(rundir)
    make_results_dirs(rundir)
    write_sample_sheet(rundir / "samples.tsv", samples)

    if not samples:
        click.echo(
            "WARNING: no samples found. samples.tsv is header-only. Provide "
            "--reads/--qc-reads/--contigs, use --test-data, or edit "
            f"{rundir / 'samples.tsv'} by hand."
        )

    click.echo(f"Run directory ready: {rundir}")
    click.echo(f"  run ID: {run_id}")
    click.echo(f"  databases: {db_dir}")
    click.echo(f"  conda envs: {envs_dir}")
    click.echo("Next steps:")
    click.echo(f"  virmake envs {rundir}  # optional: prefetch rule environments")
    click.echo(f"  virmake db {rundir}    # optional: pre-install and verify databases")
    click.echo(f"  virmake run {rundir}   # run the workflow")


@cli.command(
    "envs",
    short_help="Prefetch the workflow's conda environments.",
)
@click.argument(
    "rundir",
    type=click.Path(file_okay=False, path_type=pathlib.Path),
)
@click.option(
    "-c",
    "--threads",
    default=24,
    type=int,
    show_default=True,
    help="cores used while creating environments",
)
@click.option(
    "--clean",
    is_flag=True,
    default=False,
    help="remove ALL VirMake conda environments on this machine",
)
@click.option(
    "-y",
    "--yes",
    is_flag=True,
    default=False,
    help="skip confirmation for --clean and default locations",
)
def make_envs(rundir, threads, clean, yes):
    """Create all conda environments needed by the workflow (prefetch).

    Environments live in the prefix recorded by `virmake prep` and are
    shared across runs on this machine (content-hashed by snakemake).
    """
    rundir = resolve_rundir(rundir)
    prefix = _conda_prefix(rundir, assume_yes=yes)
    if clean:
        _confirm_remove(prefix, yes)
        return
    cmd = _snakemake_base(rundir) + [
        "--software-deployment-method",
        "conda",
        "--conda-prefix",
        str(prefix),
        "--conda-create-envs-only",
        "--cores",
        str(threads),
    ]
    _run_snakemake(cmd, description="environment creation")


def _db_check_directory(rundir: pathlib.Path) -> pathlib.Path:
    """Locate the configured run-local verification directory safely."""
    params = load_params(rundir)
    try:
        output = params["path"]["output"]
        if not isinstance(output, str) or not output.strip():
            raise ValueError("path.output must be a nonempty string")
        output_path = pathlib.Path(output).expanduser()
    except (KeyError, TypeError, ValueError) as error:
        raise click.ClickException(
            f"Invalid configured output path: {error}"
        ) from error

    if not output_path.is_absolute():
        output_path = rundir / output_path

    # Preserve symlinks for explicit validation rather than resolving them.
    if ".." in output_path.parts:
        raise click.ClickException(
            f"Refusing cleanup through a path containing '..': {output_path}"
        )

    directory = output_path / "database_checks"
    try:
        relative = directory.relative_to(rundir)
    except ValueError as error:
        raise click.ClickException(
            "Database verification cleanup requires a run-local output "
            f"directory inside {rundir}: {directory}"
        ) from error

    _validate_db_check_ancestors(rundir, relative)
    return directory


def _validate_db_check_ancestors(
    rundir: pathlib.Path,
    relative: pathlib.Path,
) -> None:
    """Reject symlink or non-directory ancestors before cleanup."""
    ancestor = rundir
    for component in relative.parts:
        ancestor = ancestor / component
        if ancestor.is_symlink():
            raise click.ClickException(
                f"Refusing database verification cleanup through symlink: {ancestor}"
            )
        if ancestor.exists() and not ancestor.is_dir():
            raise click.ClickException(
                f"Expected a directory for verification cleanup: {ancestor}"
            )


def _db_check_records(
    directory: pathlib.Path,
    selected: set[str],
) -> list[pathlib.Path]:
    """Validate every selected candidate before returning existing records."""
    records = []
    for database, filename in DATABASE_CHECK_FILES.items():
        if database not in selected:
            continue

        record = directory / filename
        if record.is_symlink():
            raise click.ClickException(
                f"Refusing cleanup of symlink verification record: {record}"
            )
        if not record.exists():
            continue
        if not record.is_file():
            raise click.ClickException(f"Expected a verification record file: {record}")
        records.append(record)

    return records


def _clean_db_setup_records(
    rundir: pathlib.Path,
    databases: tuple[str, ...],
    yes: bool,
) -> None:
    """Remove selected stable run-local verification records only."""
    selected = set(databases) if databases else set(DATABASE_CHECK_FILES)
    unsupported = selected - DATABASE_CHECK_FILES.keys()
    if unsupported:
        raise click.UsageError(
            "Verification cleanup is not supported for: "
            + ", ".join(sorted(unsupported))
            + ". DRAM currently supports setup only."
        )

    directory = _db_check_directory(rundir)
    records = _db_check_records(directory, selected)
    if not records:
        click.echo("No selected database verification records to remove.")
        return

    click.echo("Database verification records to remove:")
    for record in records:
        click.echo(f"  {record}")
    click.echo(
        "Shared installations and auxiliary database metadata will not be "
        "deleted. The next required use will revalidate these databases; "
        "revalidation may reschedule downstream analysis."
    )

    if not yes and not click.confirm(
        "Remove these verification records?",
        default=False,
    ):
        raise click.Abort()

    try:
        for record in records:
            record.unlink()
            click.echo(f"Removed verification record: {record}")
    except OSError as error:
        raise click.ClickException(
            f"Could not remove verification record: {error}"
        ) from error


@cli.command(
    "db",
    short_help="Install and verify workflow databases.",
)
@click.argument(
    "rundir",
    type=click.Path(file_okay=False, path_type=pathlib.Path),
)
@click.option(
    "-c",
    "--threads",
    default=24,
    type=int,
    show_default=True,
    help="cores used on multithreaded jobs",
)
@click.option(
    "-n",
    "--dryrun",
    is_flag=True,
    default=False,
    show_default=True,
    help="test execution",
)
@click.option(
    "--database",
    "databases",
    multiple=True,
    type=click.Choice(tuple(DATABASE_TARGETS)),
    help=(
        "Select databases for setup/verification or --clean; repeat to "
        "select multiple. Without selection, setup uses SETUP_DB and "
        "cleanup selects all migrated databases. DRAM supports setup only."
    ),
)
@click.option(
    "--clean",
    is_flag=True,
    default=False,
    help=(
        "Remove selected run-local database verification records "
        "(all migrated databases by default). The next required use "
        "revalidates installed databases; shared installations are never deleted."
    ),
)
@click.option(
    "-y",
    "--yes",
    is_flag=True,
    default=False,
    help="skip confirmation for --clean and default locations",
)
def setup_dbs(rundir, threads, dryrun, databases, clean, yes):
    """Install missing databases and reuse successful verification records.

    Explicit database selections are independent of enabled analysis stages.
    Existing installations are never implicitly rebuilt.
    """
    rundir = resolve_rundir(rundir)

    if clean:
        if dryrun:
            raise click.UsageError("--dryrun cannot be combined with --clean.")
        _clean_db_setup_records(rundir, databases, yes)
        return

    prefix = _conda_prefix(rundir, assume_yes=yes)

    # Deduplicate and preserve canonical ordering for stable arguments.
    selected = set(databases)
    targets = (
        [
            target
            for database, target in DATABASE_TARGETS.items()
            if database in selected
        ]
        if selected
        else ["SETUP_DB"]
    )

    cmd = _snakemake_base(rundir) + [
        "--software-deployment-method",
        "conda",
        "--conda-prefix",
        str(prefix),
        "--cores",
        str(threads),
    ]
    if dryrun:
        cmd.append("-n")
    cmd.extend(targets)

    _run_snakemake(cmd, description="database setup")


@cli.command(
    "run",
    context_settings=dict(ignore_unknown_options=True, allow_extra_args=True),
    short_help="Run the workflow on a prepared run directory.",
)
@click.argument(
    "rundir",
    type=click.Path(file_okay=False, path_type=pathlib.Path),
)
@click.argument(
    "workflow",
    type=click.Choice(
        [
            "all",
            "qc",
            "assembly",
            "identification",
            "mapping",
            "taxonomy",
            "function",
            "stats",
        ]
    ),
    default="all",
)
@click.option(
    "--cores",
    default=1,
    type=int,
    show_default=True,
    help="cores for local execution",
)
@click.option(
    "--slurm",
    is_flag=True,
    default=False,
    show_default=True,
    help="submit jobs via SLURM (profile: config/slurm)",
)
@click.option(
    "-n",
    "--dryrun",
    is_flag=True,
    default=False,
    show_default=True,
    help="test execution",
)
@click.option(
    "--account",
    help="SLURM account for job submission; written into config/slurm/"
    "config.yaml so subsequent runs need only --slurm.",
)
@click.pass_context
def run_workflow(ctx, rundir, workflow, cores, slurm, dryrun, account):
    """Run the workflow on a prepared run directory."""
    rundir = resolve_rundir(rundir)
    _require_report_layout(rundir)
    params = load_params(rundir)
    prefix = _conda_prefix(rundir, assume_yes=False)
    _preflight(rundir, params, prefix)

    cmd = _snakemake_base(rundir) + [
        "--workflow-profile",
        str(rundir / "config"),
        "REPORT",
        "--cores",
        str(cores),
    ]

    if slurm:
        slurm_profile_path = rundir / "config" / "slurm" / "config.yaml"
        if not slurm_profile_path.is_file():
            raise click.ClickException(
                f"{slurm_profile_path} is missing. Regenerate it with: "
                f"virmake prep {rundir} --force"
            )
        profile = yaml.safe_load(slurm_profile_path.read_text())
        if account:
            profile.setdefault("default-resources", {})["slurm_account"] = account
            with open(slurm_profile_path, "w") as fh:
                yaml.safe_dump(profile, fh, sort_keys=False)
            click.echo(f"SLURM account recorded: {slurm_profile_path}")
        if not profile.get("default-resources", {}).get("slurm_account"):
            click.echo(
                "WARNING: no SLURM account set. Many clusters require one and "
                "will reject submissions. Pass --account <ACCOUNT> or set "
                "default-resources.slurm_account in config/slurm/config.yaml.",
                err=True,
            )
        cmd += ["--profile", str(rundir / "config" / "slurm")]
    elif account:
        raise click.ClickException("--account requires --slurm.")
    if dryrun:
        cmd.append("-n")
    cmd += list(ctx.args)

    cmd += [
        "--config",
        f"report_target={workflow}",
        "--forcerun",
        "combine_report_manifest",
        "build_report",
    ]

    click.echo("Starting workflow...")
    elapsed = _run_snakemake(cmd, description="workflow")
    if not dryrun:
        bench = rundir / "results" / "benchmark" / "total_time.txt"
        bench.parent.mkdir(parents=True, exist_ok=True)
        bench.write_text(f"{elapsed:.1f} seconds\n")


if __name__ == "__main__":
    cli()
