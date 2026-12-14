"""Export Snakemake job DAGs for a prepared VirMake run directory."""

import argparse
import shutil
import subprocess
import sys
from pathlib import Path

from virmake.paths import snakefile

TARGETS = (
    "QC",
    "ASSEMBLY",
    "IDENTIFICATION",
    "MAPPING",
    "TAXONOMY",
    "FUNCTION",
    "STATS",
    "ALL",
)


def export_dags(
    rundir: Path,
    destination: Path,
    targets: list[str],
) -> None:
    rundir = rundir.expanduser().resolve()
    destination = destination.expanduser().resolve()
    config = rundir / "config" / "params.yaml"

    if not config.is_file():
        raise ValueError(f"missing prepared-run configuration: {config}")

    renderer = shutil.which("snakevision")
    if renderer is None:
        raise ValueError(
            "snakevision is unavailable; run this task in the devtools environment"
        )

    destination.mkdir(parents=True, exist_ok=True)

    for target in targets:
        for graph_type in ("dag", "rulegraph", "filegraph"):
            graph_options = {
                "dag": ["--dag", "dot"],
                "rulegraph": ["--rulegraph"],
                "filegraph": ["--filegraph"],
            }
            command = [
                sys.executable,
                "-m",
                "snakemake",
                "--snakefile",
                str(snakefile()),
                "--directory",
                str(rundir),
                "--configfile",
                str(config),
                "--cores",
                "1",
                "--forceall",
                target,
                *graph_options[graph_type],
            ]

            print(f"Exporting {target} {graph_type}...", flush=True)
            result = subprocess.run(
                command,
                capture_output=True,
                text=True,
                timeout=600,
            )

            if result.returncode != 0:
                raise RuntimeError(
                    f"Graph construction failed for {target} ({graph_type}):\n"
                    f"{result.stdout}\n{result.stderr}"
                )

            graph = result.stdout.strip()
            if not graph.startswith("digraph") or not graph.endswith("}"):
                raise RuntimeError(
                    f"Unexpected DOT output for {target} ({graph_type}):\n"
                    f"{result.stdout}\n{result.stderr}"
                )

            output = destination / f"{target.lower()}.{graph_type}.dot"
            output.write_text(graph + "\n", encoding="utf-8")

            if graph_type == "rulegraph":
                svg = destination / f"{target.lower()}.rulegraph.svg"
                rendered = subprocess.run(
                    [
                        renderer,
                        "-o",
                        str(svg),
                        str(output),
                    ],
                    capture_output=True,
                    text=True,
                    timeout=120,
                )
                if rendered.returncode != 0:
                    raise RuntimeError(
                        f"Snakevision rendering failed for {target}:\n"
                        f"{rendered.stdout}\n{rendered.stderr}"
                    )
                if not svg.is_file() or svg.stat().st_size == 0:
                    raise RuntimeError(
                        f"Snakevision did not produce a nonempty SVG: {svg}"
                    )

                print(f"  {svg}", flush=True)
            else:
                print(f"  {output}", flush=True)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("rundir", type=Path)
    parser.add_argument(
        "--output",
        type=Path,
        default=Path("devtools/dags"),
    )
    parser.add_argument(
        "--targets",
        nargs="+",
        choices=TARGETS,
        default=list(TARGETS),
    )
    args = parser.parse_args()

    try:
        export_dags(args.rundir, args.output, args.targets)
    except (ValueError, RuntimeError, subprocess.TimeoutExpired) as exc:
        parser.exit(1, f"ERROR: {exc}\n")


if __name__ == "__main__":
    main()
