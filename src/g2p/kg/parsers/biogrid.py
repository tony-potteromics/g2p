"""BioGRID physical intraspecies PPI and Swiss-Prot xref parser."""

from __future__ import annotations

import io
import zipfile
from collections import defaultdict
from pathlib import Path

from g2p.contract import SPECIES_TAXON
from g2p.contract.schema import UNIPROT_RE
from g2p.kg.parsers.ncbi import GeneUniverse

_TAXON_TO_SPECIES: dict[str, str] = {v.split(":", 1)[1]: k for k, v in SPECIES_TAXON.items()}


def _extract_uniprot_xrefs(raw_field: str, out: set[str]) -> None:
    if not raw_field or raw_field == "-":
        return
    for acc in raw_field.split("|"):
        acc = acc.strip()
        if not acc or acc == "-":
            continue
        curie = f"UniProtKB:{acc}"
        if UNIPROT_RE.fullmatch(curie):
            out.add(curie)


def parse_biogrid(
    biogrid_zip_path: Path,
    universes: dict[str, GeneUniverse],
) -> tuple[dict[str, list[tuple[str, str, str, str, str]]], dict[str, dict[str, set[str]]]]:
    """Stream BioGRID tab3 directly from ``.zip`` for physical intraspecies PPIs."""
    # [n_low, n_high, pubs_set]
    ppi_agg: dict[str, dict[tuple[str, str], list[object]]] = {sp: {} for sp in universes}
    uniprot_xrefs: dict[str, dict[str, set[str]]] = {sp: defaultdict(set) for sp in universes}

    with zipfile.ZipFile(biogrid_zip_path, "r") as zf:
        tab3_members = [name for name in zf.namelist() if name.endswith(".txt")]
        if not tab3_members:
            raise ValueError(f"No .txt file inside BioGRID archive: {biogrid_zip_path}")
        with zf.open(tab3_members[0], "r") as raw_fh:
            text_fh = io.TextIOWrapper(raw_fh, encoding="utf-8", errors="replace", newline="")
            for raw_line in text_fh:
                if raw_line.startswith("#"):
                    continue
                parts = raw_line.rstrip("\r\n").split("\t")
                if len(parts) < 27:
                    continue
                tax_a, tax_b = parts[15], parts[16]
                if tax_a != tax_b or tax_a not in _TAXON_TO_SPECIES:
                    continue
                if parts[12] != "physical":
                    continue

                sp = _TAXON_TO_SPECIES[tax_a]
                univ = universes[sp]
                gene_a = f"NCBIGene:{parts[1]}"
                gene_b = f"NCBIGene:{parts[2]}"
                if gene_a not in univ.symbols or gene_b not in univ.symbols:
                    continue

                _extract_uniprot_xrefs(parts[23], uniprot_xrefs[sp][gene_a])
                _extract_uniprot_xrefs(parts[26], uniprot_xrefs[sp][gene_b])

                if gene_a == gene_b:
                    continue

                throughput = parts[17]
                tp_tokens = (
                    set(throughput.split("|")) if throughput and throughput != "-" else set()
                )
                is_low = "Low Throughput" in tp_tokens
                is_high = "High Throughput" in tp_tokens
                if not (is_low or is_high):
                    continue

                src_id, dst_id = (gene_a, gene_b) if gene_a < gene_b else (gene_b, gene_a)
                entry = ppi_agg[sp].get((src_id, dst_id))
                if entry is None:
                    entry = [0, 0, set()]
                    ppi_agg[sp][(src_id, dst_id)] = entry
                if is_low:
                    entry[0] = int(entry[0]) + 1
                if is_high:
                    entry[1] = int(entry[1]) + 1

                pub = parts[14].strip()
                if pub and pub != "-":
                    pubs = entry[2]
                    assert isinstance(pubs, set)
                    pubs.add(pub)

    edges: dict[str, list[tuple[str, str, str, str, str]]] = {}
    for sp, sp_agg in ppi_agg.items():
        rows: list[tuple[str, str, str, str, str]] = []
        for (src_id, dst_id), (n_low, n_high, pubs) in sorted(sp_agg.items()):
            assert isinstance(pubs, set)
            rows.append((src_id, dst_id, str(n_low), str(n_high), str(max(1, len(pubs)))))
        edges[sp] = rows

    return edges, uniprot_xrefs
