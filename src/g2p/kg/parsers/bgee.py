"""Bgee expression calls parser for standalone UBERON tissue layers."""

from __future__ import annotations

import math
from pathlib import Path

from g2p.contract.schema import UBERON_RE
from g2p.kg._io import open_text_stream
from g2p.kg.obo import OntologyGraph
from g2p.kg.parsers.ncbi import GeneUniverse

_QUALITY_RANK: dict[str, int] = {
    "silver quality": 1,
    "gold quality": 2,
}
_RANK_TO_QUALITY: dict[int, str] = {v: k for k, v in _QUALITY_RANK.items()}


def parse_bgee_species(
    bgee_path: Path,
    universe: GeneUniverse,
    uberon_obo: OntologyGraph,
) -> tuple[dict[str, str], list[tuple[str, str, str, str, str]]]:
    """Stream Bgee advanced expression calls and aggregate per ``(gene_id, uberon_id)``."""
    gene_cache: dict[tuple[str, str], str | None] = {}
    anat_cache: dict[str, str | None] = {}
    # (gene_id, tissue_id) -> [best_quality_rank, max_score, min_fdr]
    agg: dict[tuple[str, str], list[float]] = {}

    with open_text_stream(bgee_path) as fh:
        header_line = fh.readline()
        if not header_line:
            raise ValueError(f"Empty Bgee TSV file: {bgee_path}")
        cols = [c.strip('"') for c in header_line.rstrip("\r\n").split("\t")]
        idx_map = {name: i for i, name in enumerate(cols)}
        i_gid = idx_map["Gene ID"]
        i_gname = idx_map["Gene name"]
        i_anat = idx_map["Anatomical entity ID"]
        i_expr = idx_map["Expression"]
        i_qual = idx_map["Call quality"]
        i_fdr = idx_map["FDR"]
        i_score = idx_map["Expression score"]
        max_idx = max(i_gid, i_gname, i_anat, i_expr, i_qual, i_fdr, i_score)

        for raw_line in fh:
            parts = raw_line.rstrip("\r\n").split("\t", max_idx + 1)
            if len(parts) <= max_idx:
                continue
            if parts[i_expr] != "present":
                continue
            qual_rank = _QUALITY_RANK.get(parts[i_qual])
            if qual_rank is None:
                continue

            anat_raw = parts[i_anat]
            if anat_raw not in anat_cache:
                if "∩" not in anat_raw and anat_raw.startswith("UBERON:"):
                    resolved_anat = uberon_obo.resolve_id(anat_raw)
                    anat_cache[anat_raw] = (
                        resolved_anat
                        if resolved_anat is not None and UBERON_RE.fullmatch(resolved_anat)
                        else None
                    )
                else:
                    anat_cache[anat_raw] = None
            tissue_id = anat_cache[anat_raw]
            if tissue_id is None:
                continue

            ens_id = parts[i_gid]
            sym_hint = parts[i_gname].strip('"')
            gkey = (ens_id, sym_hint)
            if gkey not in gene_cache:
                gene_cache[gkey] = universe.resolve_ensembl(ens_id, symbol_hint=sym_hint)
            gene_id = gene_cache[gkey]
            if gene_id is None:
                continue

            try:
                fdr = float(parts[i_fdr])
                score = float(parts[i_score])
            except ValueError:
                continue
            if not (math.isfinite(fdr) and math.isfinite(score)):
                continue
            if not (0.0 <= fdr <= 1.0 and 0.0 <= score <= 100.0):
                continue

            ekey = (gene_id, tissue_id)
            cur = agg.get(ekey)
            if cur is None:
                agg[ekey] = [float(qual_rank), score, fdr]
            else:
                if qual_rank > cur[0]:
                    cur[0] = float(qual_rank)
                if score > cur[1]:
                    cur[1] = score
                if fdr < cur[2]:
                    cur[2] = fdr

    active_nodes: dict[str, str] = {}
    rows: list[tuple[str, str, str, str, str]] = []
    for (gene_id, tissue_id), (rank_f, score, fdr) in sorted(agg.items()):
        active_nodes[tissue_id] = uberon_obo.terms[tissue_id]
        rows.append(
            (
                gene_id,
                tissue_id,
                _RANK_TO_QUALITY[int(rank_f)],
                f"{score:.6g}",
                f"{fdr:.6g}",
            )
        )
    return active_nodes, rows
