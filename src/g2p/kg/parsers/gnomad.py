"""gnomAD v4.1 human constraint metrics parser."""

from __future__ import annotations

import math
from dataclasses import dataclass
from pathlib import Path

from g2p.kg._io import open_text_stream
from g2p.kg.parsers.ncbi import GeneUniverse


@dataclass(frozen=True)
class GnomadMetrics:
    """Selected transcript-level constraint and CDS metrics for a human gene."""

    cds_length: int | None
    num_coding_exons: int | None
    gnomad_pli: float | None
    gnomad_loeuf: float | None
    gnomad_lof_oe: float | None
    gnomad_mis_oe: float | None
    gnomad_mis_z: float | None
    gnomad_syn_z: float | None


def _opt_pos_int(raw: str) -> int | None:
    if not raw or raw == "NA":
        return None
    try:
        val = int(raw)
    except ValueError:
        return None
    return val if val >= 1 else None


def _opt_float(
    raw: str, *, min_val: float | None = None, max_val: float | None = None
) -> float | None:
    if not raw or raw == "NA":
        return None
    try:
        val = float(raw)
    except ValueError:
        return None
    if not math.isfinite(val):
        return None
    if min_val is not None and val < min_val:
        if min_val == 0.0 and val > -1e-12:
            val = 0.0
        else:
            return None
    if max_val is not None and val > max_val:
        if max_val == 1.0 and val < 1.0 + 1e-12:
            val = 1.0
        else:
            return None
    return val


def parse_gnomad_constraints(
    gnomad_path: Path,
    human: GeneUniverse,
) -> dict[str, GnomadMetrics]:
    """Parse gnomAD constraint metrics, preferring MANE Select / canonical ENST transcripts."""
    best_by_gene: dict[str, tuple[tuple[int, int, int, int, int, str], GnomadMetrics]] = {}

    with open_text_stream(gnomad_path) as fh:
        header_line = fh.readline()
        if not header_line:
            raise ValueError(f"Empty gnomAD constraint file: {gnomad_path}")
        cols = header_line.rstrip("\r\n").split("\t")
        idx = {name: i for i, name in enumerate(cols)}

        i_gene = idx["gene"]
        i_gid = idx["gene_id"]
        i_tr = idx["transcript"]
        i_can = idx["canonical"]
        i_mane = idx["mane_select"]
        i_pli = idx["lof.pLI"]
        i_loeuf = idx["lof.oe_ci.upper"]
        i_lof_oe = idx["lof.oe"]
        i_mis_oe = idx["mis.oe"]
        i_mis_z = idx["mis.z_score"]
        i_syn_z = idx["syn.z_score"]
        i_cds = idx["cds_length"]
        i_exons = idx["num_coding_exons"]

        for raw_line in fh:
            parts = raw_line.rstrip("\r\n").split("\t")
            if len(parts) <= i_exons:
                continue

            raw_gid = parts[i_gid]
            transcript = parts[i_tr]
            symbol_hint = parts[i_gene].strip()
            if raw_gid.startswith("ENSG"):
                gene_id = human.resolve_ensembl(raw_gid, symbol_hint=symbol_hint)
            elif raw_gid.isdigit():
                cand = f"NCBIGene:{raw_gid}"
                gene_id = cand if cand in human.symbols else None
            else:
                gene_id = None

            if gene_id is None:
                continue

            cds_len = _opt_pos_int(parts[i_cds])
            n_exons = _opt_pos_int(parts[i_exons])
            pli = _opt_float(parts[i_pli], min_val=0.0, max_val=1.0)
            loeuf = _opt_float(parts[i_loeuf], min_val=0.0)
            lof_oe = _opt_float(parts[i_lof_oe], min_val=0.0)
            mis_oe = _opt_float(parts[i_mis_oe], min_val=0.0)
            mis_z = _opt_float(parts[i_mis_z])
            syn_z = _opt_float(parts[i_syn_z])

            rank = (
                1 if parts[i_mane] == "true" else 0,
                1 if parts[i_can] == "true" else 0,
                1 if transcript.startswith("ENST") else 0,
                1 if loeuf is not None else 0,
                cds_len or 0,
                transcript,
            )
            metrics = GnomadMetrics(
                cds_length=cds_len,
                num_coding_exons=n_exons,
                gnomad_pli=pli,
                gnomad_loeuf=loeuf,
                gnomad_lof_oe=lof_oe,
                gnomad_mis_oe=mis_oe,
                gnomad_mis_z=mis_z,
                gnomad_syn_z=syn_z,
            )

            prev = best_by_gene.get(gene_id)
            if prev is None or rank > prev[0]:
                best_by_gene[gene_id] = (rank, metrics)

    return {gid: val[1] for gid, val in best_by_gene.items()}
