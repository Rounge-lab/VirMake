"""Verify into a fresh sibling manifest, then publish successful completion.

The public manifest is invalidated after path-safety checks, before verification.
Artifact paths retain the same base directory as the public manifest.

Assumes no concurrent writers. This is manifest publication only, not a
transaction across scientific outputs or upstream producer execution.
"""

import argparse
import json
import os
from pathlib import Path
import subprocess
import tempfile


def check_ancestors(path):
    for ancestor in path.parents:
        if ancestor.is_symlink():
            raise ValueError(
                f"directory symlink is unsupported: {ancestor}"
            )
        if ancestor.exists() and not ancestor.is_dir():
            raise ValueError(f"expected directory: {ancestor}")


def check_file_destination(path):
    check_ancestors(path)
    if path.is_symlink():
        raise ValueError(f"publication over symlink: {path}")
    if path.exists() and not path.is_file():
        raise ValueError(f"expected publication file: {path}")


def validate_candidate(path, run_id):
    if path.is_symlink() or not path.is_file():
        raise ValueError(f"missing regular candidate manifest: {path}")

    document = json.loads(path.read_text(encoding="utf-8"))
    if (
        not isinstance(document, dict)
        or document.get("schema_version") != "0.5.0"
    ):
        raise ValueError("unsupported candidate manifest envelope")

    producer = document.get("producer")
    if (
        not isinstance(producer, dict)
        or producer.get("name") != "virmake"
        or not isinstance(producer.get("version"), str)
        or not producer["version"].strip()
        or producer.get("run_id") != run_id
    ):
        raise ValueError("candidate producer/run identity mismatch")

    if not isinstance(document.get("dimensions"), dict):
        raise ValueError("missing candidate dimension catalog")

    artifacts = document.get("artifacts")
    if not isinstance(artifacts, list) or not artifacts:
        raise ValueError("stage candidate has no artifact declarations")

    for artifact in artifacts:
        if not isinstance(artifact, dict):
            raise ValueError("invalid candidate artifact declaration")

        verification = artifact.get("verification")
        if (
            artifact.get("status") != "complete"
            or not isinstance(verification, dict)
            or verification.get("status") != "ok"
        ):
            raise ValueError(
                f"unsuccessful candidate artifact: {artifact.get('id')!r}"
            )


def run(args):
    if not isinstance(args.run_id, str) or not args.run_id.strip():
        raise ValueError("run_id must be non-blank")

    for path in (args.manifest, args.spec):
        if ".." in path.parts:
            raise ValueError(f"path traversal is unsupported: {path}")

    manifest = args.manifest.absolute()
    spec = args.spec.absolute()

    check_file_destination(manifest)
    check_ancestors(spec)

    if manifest.resolve() == spec.resolve():
        raise ValueError("manifest destination overlaps verification spec")

    manifest.parent.mkdir(parents=True, exist_ok=True)

    # A safe new verification attempt must not retain old completion evidence.
    manifest.unlink(missing_ok=True)

    if not spec.is_file():
        raise ValueError(f"missing verification spec: {spec}")

    # Reserve a unique sibling pathname, then remove the reservation:
    # coda must create a fresh manifest rather than update an existing one.
    descriptor, name = tempfile.mkstemp(
        dir=manifest.parent,
        prefix=f".{manifest.stem}.verification.",
        suffix=".json",
    )
    os.close(descriptor)
    candidate = Path(name)
    candidate.unlink()

    try:
        subprocess.run(
            [
                "workflow-coda",
                "verify",
                str(candidate),
                "--spec",
                str(spec),
                "--run-id",
                args.run_id,
                "--on-failure",
                "fail",
            ],
            check=True,
        )

        validate_candidate(candidate, args.run_id)
        check_file_destination(manifest)
        os.replace(candidate, manifest)
    finally:
        candidate.unlink(missing_ok=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--spec", type=Path, required=True)
    parser.add_argument("--run-id", required=True)
    run(parser.parse_args())


if __name__ == "__main__":
    main()
