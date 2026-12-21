"""Capture identification execution evidence inside producer environments."""

import argparse

# This module is executed directly by producer shell commands.
from assembly_provenance import tool_record, write_json


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--name", required=True)
    parser.add_argument(
        "--status",
        choices=("completed", "skipped_empty"),
        required=True,
    )
    parser.add_argument("--output", required=True)
    parser.add_argument("command", nargs=argparse.REMAINDER)
    args = parser.parse_args()

    command = args.command
    if command and command[0] == "--":
        command = command[1:]
    if not command:
        parser.error("a version command is required after --")

    write_json(
        args.output,
        {
            "schema_version": "1.0",
            "status": args.status,
            "tool": tool_record(args.name, command),
        },
    )


if __name__ == "__main__":
    main()
