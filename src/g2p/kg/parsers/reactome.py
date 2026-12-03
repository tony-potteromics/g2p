"""Reactome pathway and ``NCBI2Reactome`` parser."""

from __future__ import annotations

import re
from collections import defaultdict
from pathlib import Path

from g2p.kg._io import fmt_pipe, open_text_stream
from g2p.kg.parsers.ncbi import GeneUniverse

_REACTOME_SPECIES_MAP: dict[str, str] = {
    "Homo sapiens": "human",
    "Mus musculus": "mouse",
}

_PATHWAY_RE_BY_SPECIES: dict[str, re.Pattern[str]] = {
    "human": re.compile(r"^R-HSA-\d+$"),
    "mouse": re.compile(r"^R-MMU-\d+$"),
}


def parse_reactome(
    ncbi2reactome_path: Path,
    reactome_pathways_path: Path,
    universes: dict[str, GeneUniverse],
) -> tuple[dict[str, dict[str, str]], dict[str, list[tuple[str, str, str]]]]:
    """Parse Reactome gene-to-pathway edges and active pathway nodes for human and mouse."""
    pathway_names: dict[str, dict[str, str]] = {sp: {} for sp in universes}
    with open_text_stream(reactome_pathways_path) as fh:
        for raw_line in fh:
            parts = raw_line.rstrip("\r\n").split("\t")
            if len(parts) < 3:
                continue
            sp = _REACTOME_SPECIES_MAP.get(parts[2].strip())
            if sp is None:
                continue
            pid = parts[0].strip()
            if _PATHWAY_RE_BY_SPECIES[sp].fullmatch(pid):
                pathway_names[sp][pid] = parts[1].strip() or pid

    edge_evs: dict[str, dict[tuple[str, str], set[str]]] = {
        sp: defaultdict(set) for sp in universes
    }
    active_nodes: dict[str, dict[str, str]] = {sp: {} for sp in universes}

    with open_text_stream(ncbi2reactome_path) as fh:
        for raw_line in fh:
            parts = raw_line.rstrip("\r\n").split("\t")
            if len(parts) < 6:
                continue
            sp = _REACTOME_SPECIES_MAP.get(parts[5].strip())
            if sp is None:
                continue
            raw_gid = parts[0].strip()
            if not raw_gid.isdigit():
                continue
            gene_id = f"NCBIGene:{raw_gid}"
            if gene_id not in universes[sp].symbols:
                continue

            pid = parts[1].strip()
            if not _PATHWAY_RE_BY_SPECIES[sp].fullmatch(pid):
                continue
            ev = parts[4].strip()
            if not ev:
                continue

            target_id = f"Reactome:{pid}"
            edge_evs[sp][(gene_id, target_id)].add(ev)
            if target_id not in active_nodes[sp]:
                active_nodes[sp][target_id] = pathway_names[sp].get(pid) or parts[3].strip() or pid

    edges: dict[str, list[tuple[str, str, str]]] = {}
    for sp, sp_edges in edge_evs.items():
        edges[sp] = [(src, dst, fmt_pipe(evs)) for (src, dst), evs in sorted(sp_edges.items())]

    return active_nodes, edges
