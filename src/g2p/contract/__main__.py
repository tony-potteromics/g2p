"""CLI entrypoint for ``python -m g2p.contract``."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from g2p.contract.archive import pack_snapshot, unpack_snapshot
from g2p.contract.validator import SnapshotValidationError, validate_snapshot


def main(argv: list[str] | None = None) -> int:
    """Run ``g2p.contract`` CLI subcommands."""
    parser = argparse.ArgumentParser(prog="python -m g2p.contract")
    subparsers = parser.add_subparsers(dest="command", required=True)

    p_val = subparsers.add_parser("validate", help="Validate a snapshot directory")
    p_val.add_argument("snapshot_dir", type=Path, help="Path to snapshot directory")

    p_pack = subparsers.add_parser("pack", help="Validate and pack snapshot into .tar.gz")
    p_pack.add_argument("snapshot_dir", type=Path, help="Path to snapshot directory")
    p_pack.add_argument("-o", "--output", type=Path, required=True, help="Output .tar.gz path")

    p_unpack = subparsers.add_parser("unpack", help="Unpack and validate snapshot archive")
    p_unpack.add_argument("archive_path", type=Path, help="Path to .tar.gz archive")
    p_unpack.add_argument("-d", "--dest", type=Path, required=True, help="Destination directory")
    p_unpack.add_argument(
        "--no-verify-sha256",
        action="store_true",
        help="Skip .sha256 sidecar verification",
    )

    args = parser.parse_args(argv)

    try:
        if args.command == "validate":
            report = validate_snapshot(args.snapshot_dir, raise_on_error=False)
            if not report.is_valid:
                for err in report.errors:
                    print(f"ERROR: {err}", file=sys.stderr)
                return 1
            print(json.dumps({"status": "valid", "summary": report.summary}, indent=2))
            return 0

        if args.command == "pack":
            out = pack_snapshot(args.snapshot_dir, args.output)
            print(f"Packed snapshot to {out} (with {out}.sha256)")
            return 0

        if args.command == "unpack":
            snap = unpack_snapshot(
                args.archive_path,
                args.dest,
                verify_sha256=not args.no_verify_sha256,
            )
            print(f"Unpacked and validated {snap.manifest.snapshot_id} at {snap.root}")
            return 0
    except (SnapshotValidationError, ValueError, FileNotFoundError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
