"""ETL parsers and snapshot builder for raw biological data sources."""

from g2p.kg.builder import build_snapshot
from g2p.kg.sources import SourcePaths, resolve_source_paths

__all__ = [
    "SourcePaths",
    "build_snapshot",
    "resolve_source_paths",
]
