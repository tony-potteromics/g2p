"""CLI entrypoint for ``python -m g2p.kg``."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from g2p.contract import SnapshotValidationError, pack_snapshot, validate_snapshot
from g2p.kg.builder import build_snapshot
from g2p.kg.sources import resolve_source_paths


def main(argv: list[str] | None = None) -> int:
    """Run ``g2p.kg`` CLI subcommands."""
    parser = argparse.ArgumentParser(prog="python -m g2p.kg")
    subparsers = parser.add_subparsers(dest="command", required=True)

    p_build = subparsers.add_parser("build", help="Build and validate a full v1 snapshot")
    p_build.add_argument(
        "-o", "--output", type=Path, required=True, help="Output snapshot directory"
    )
    p_build.add_argument("--snapshot-id", default="g2p-v1", help="Snapshot ID in manifest.json")
    p_build.add_argument("--repo-root", type=Path, default=Path.cwd(), help="Repository root path")
    p_build.add_argument("--sources", type=Path, default=None, help="Path to sources.yaml")
    p_build.add_argument(
        "--pack",
        type=Path,
        default=None,
        help="Optional output .tar.gz archive path after building",
    )

    args = parser.parse_args(argv)

    try:
        if args.command == "build":
            repo_root = args.repo_root.resolve()
            sources = resolve_source_paths(repo_root, args.sources)
            snap = build_snapshot(
                args.output,
                repo_root=repo_root,
                sources=sources,
                snapshot_id=args.snapshot_id,
            )
            report = validate_snapshot(snap.root, raise_on_error=True)
            payload: dict[str, object] = {"status": "built", "summary": report.summary}
            if args.pack is not None:
                archive_path = pack_snapshot(snap.root, args.pack)
                payload["archive"] = str(archive_path)
            print(json.dumps(payload, indent=2))
            return 0
    except (SnapshotValidationError, FileNotFoundError, KeyError, ValueError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
