"""OBO ontology parser and memoized upward ``is_a`` ancestor traversal."""

from __future__ import annotations

from collections import defaultdict, deque
from dataclasses import dataclass, field
from pathlib import Path

from g2p.kg._io import open_text_stream


@dataclass
class OntologyGraph:
    """In-memory OBO ``is_a`` DAG supporting ``alt_id`` resolution and ancestor BFS."""

    terms: dict[str, str]
    namespaces: dict[str, str]
    parents: dict[str, tuple[str, ...]]
    alt_to_primary: dict[str, str]
    data_version: str | None = None
    _ancestor_cache: dict[tuple[str, int], dict[str, int]] = field(
        default_factory=dict, init=False, repr=False
    )

    def resolve_id(self, raw_id: str) -> str | None:
        """Resolve primary or ``alt_id`` to an active primary term ID, or ``None``."""
        if raw_id in self.terms:
            return raw_id
        primary = self.alt_to_primary.get(raw_id)
        if primary is not None and primary in self.terms:
            return primary
        return None

    def shortest_ancestors(self, term_id: str, targets: frozenset[str]) -> dict[str, int]:
        """Return ``{target_id: min_is_a_steps}`` reachable upward from ``term_id``."""
        resolved = self.resolve_id(term_id)
        if resolved is None:
            return {}
        cache_key = (resolved, id(targets))
        cached = self._ancestor_cache.get(cache_key)
        if cached is not None:
            return cached

        hits: dict[str, int] = {}
        queue: deque[tuple[str, int]] = deque([(resolved, 0)])
        seen: set[str] = {resolved}
        while queue:
            cur, dist = queue.popleft()
            if cur in targets and cur not in hits:
                hits[cur] = dist
            for parent in self.parents.get(cur, ()):
                parent_id = self.resolve_id(parent)
                if parent_id is not None and parent_id not in seen:
                    seen.add(parent_id)
                    queue.append((parent_id, dist + 1))

        self._ancestor_cache[cache_key] = hits
        return hits


def load_obo(path: Path) -> OntologyGraph:
    """Parse ``[Term]`` stanzas from an OBO file, excluding obsolete terms."""
    terms: dict[str, str] = {}
    namespaces: dict[str, str] = {}
    parents_map: dict[str, list[str]] = defaultdict(list)
    alt_to_primary: dict[str, str] = {}
    data_version: str | None = None

    in_term = False
    cur_id = ""
    cur_name = ""
    cur_ns = ""
    cur_alts: list[str] = []
    cur_parents: list[str] = []
    cur_obsolete = False

    def flush() -> None:
        if not in_term or not cur_id or cur_obsolete:
            return
        terms[cur_id] = cur_name or cur_id
        if cur_ns:
            namespaces[cur_id] = cur_ns
        if cur_parents:
            parents_map[cur_id] = sorted(set(cur_parents))
        for alt in cur_alts:
            alt_to_primary.setdefault(alt, cur_id)

    with open_text_stream(path) as fh:
        for raw_line in fh:
            line = raw_line.rstrip("\r\n")
            if not in_term and line.startswith("data-version:") and data_version is None:
                data_version = line.split(":", 1)[1].strip()
                continue
            if line == "[Term]":
                flush()
                in_term = True
                cur_id = ""
                cur_name = ""
                cur_ns = ""
                cur_alts = []
                cur_parents = []
                cur_obsolete = False
                continue
            if line.startswith("[") and line.endswith("]"):
                flush()
                in_term = False
                continue
            if not in_term:
                continue
            if line.startswith("id: "):
                cur_id = line[4:].strip()
            elif line.startswith("name: "):
                cur_name = line[6:].strip()
            elif line.startswith("namespace: "):
                cur_ns = line[11:].strip()
            elif line.startswith("alt_id: "):
                cur_alts.append(line[8:].strip())
            elif line.startswith("is_a: "):
                parent = line[6:].split(" ! ", 1)[0].strip()
                if parent:
                    cur_parents.append(parent)
            elif line == "is_obsolete: true":
                cur_obsolete = True

    flush()
    parents_frozen = {k: tuple(v) for k, v in parents_map.items()}
    return OntologyGraph(
        terms=terms,
        namespaces=namespaces,
        parents=parents_frozen,
        alt_to_primary=alt_to_primary,
        data_version=data_version,
    )
