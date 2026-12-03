"""NCBI Gene parsers: ``gene_info.gz``, ``gene2pubmed.gz``, and ``gene2go.gz``."""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path

from g2p.contract import (
    ALLOWED_GO_EVIDENCE_CODES,
    FORBIDDEN_GO_EVIDENCE_CODES,
    SPECIES_TAXON,
)
from g2p.contract.schema import ALLOWED_XREF_PREFIXES, MGI_RE, validate_xref_curie
from g2p.kg._io import fmt_pipe, open_text_stream
from g2p.kg.obo import OntologyGraph

_TAXON_TO_SPECIES: dict[str, str] = {v.split(":", 1)[1]: k for k, v in SPECIES_TAXON.items()}

_GO_NS_TO_ASPECT: dict[str, str] = {
    "biological_process": "BP",
    "molecular_function": "MF",
    "cellular_component": "CC",
}

_GO_CAT_TO_ASPECT: dict[str, str] = {
    "Process": "BP",
    "Function": "MF",
    "Component": "CC",
}


@dataclass
class GeneUniverse:
    """Protein-coding gene universe and cross-reference index for one species."""

    species: str
    taxon_id: str
    symbols: dict[str, str] = field(default_factory=dict)
    xrefs: dict[str, set[str]] = field(default_factory=lambda: defaultdict(set))
    ensembl_to_genes: dict[str, set[str]] = field(default_factory=lambda: defaultdict(set))
    hgnc_to_genes: dict[str, set[str]] = field(default_factory=lambda: defaultdict(set))
    mgi_to_genes: dict[str, set[str]] = field(default_factory=lambda: defaultdict(set))

    def resolve_candidates(
        self,
        candidates: set[str] | None,
        symbol_hint: str | None = None,
    ) -> str | None:
        """Resolve candidate ``NCBIGene`` IDs, disambiguating ties via symbol when unique."""
        if not candidates:
            return None
        if len(candidates) == 1:
            return next(iter(candidates))
        if symbol_hint:
            matches = [gid for gid in candidates if self.symbols.get(gid) == symbol_hint]
            if len(matches) == 1:
                return matches[0]
        return None

    def resolve_ensembl(self, ensembl_id: str, symbol_hint: str | None = None) -> str | None:
        """Resolve an Ensembl gene ID (e.g., ``ENSG...``) to a unique ``NCBIGene`` ID."""
        return self.resolve_candidates(self.ensembl_to_genes.get(ensembl_id), symbol_hint)

    def resolve_hgnc(self, hgnc_id: str, symbol_hint: str | None = None) -> str | None:
        """Resolve an ``HGNC:...`` CURIE to a unique ``NCBIGene`` ID."""
        return self.resolve_candidates(self.hgnc_to_genes.get(hgnc_id), symbol_hint)

    def resolve_mgi(self, mgi_id: str, symbol_hint: str | None = None) -> str | None:
        """Resolve an ``MGI:...`` CURIE to a unique ``NCBIGene`` ID."""
        return self.resolve_candidates(self.mgi_to_genes.get(mgi_id), symbol_hint)


def _normalize_ncbi_xref(raw_xref: str) -> str | None:
    if ":" not in raw_xref:
        return None
    prefix, local_id = raw_xref.split(":", 1)
    if prefix in ("HGNC", "MGI") and local_id.startswith(f"{prefix}:"):
        local_id = local_id[len(prefix) + 1 :]
    if prefix not in ALLOWED_XREF_PREFIXES:
        return None
    curie = f"{prefix}:{local_id}"
    try:
        return validate_xref_curie(curie)
    except ValueError:
        return None


def parse_gene_info(gene_info_path: Path) -> dict[str, GeneUniverse]:
    """Build protein-coding ``GeneUniverse`` objects for human and mouse."""
    universes = {
        sp: GeneUniverse(species=sp, taxon_id=tax_curie.split(":", 1)[1])
        for sp, tax_curie in SPECIES_TAXON.items()
    }
    target_prefixes = tuple(f"{tax}\t" for tax in _TAXON_TO_SPECIES)

    with open_text_stream(gene_info_path) as fh:
        for raw_line in fh:
            if raw_line.startswith("#") or not raw_line.startswith(target_prefixes):
                continue
            parts = raw_line.rstrip("\r\n").split("\t")
            if len(parts) < 10 or parts[9] != "protein-coding":
                continue
            sp = _TAXON_TO_SPECIES[parts[0]]
            univ = universes[sp]
            gene_id = f"NCBIGene:{parts[1]}"
            univ.symbols[gene_id] = parts[2].strip() or gene_id

            raw_xrefs = parts[5]
            if raw_xrefs and raw_xrefs != "-":
                for raw_x in raw_xrefs.split("|"):
                    curie = _normalize_ncbi_xref(raw_x)
                    if curie is None:
                        continue
                    univ.xrefs[gene_id].add(curie)
                    pfx, val = curie.split(":", 1)
                    if pfx == "Ensembl":
                        univ.ensembl_to_genes[val].add(gene_id)
                    elif pfx == "HGNC":
                        univ.hgnc_to_genes[curie].add(gene_id)
                    elif pfx == "MGI":
                        univ.mgi_to_genes[curie].add(gene_id)
    return universes


def supplement_mgi_mappings(mouse: GeneUniverse, mgi_entrez_path: Path) -> int:
    """Supplement missing ``MGI -> NCBIGene`` links from ``MGI_EntrezGene.rpt``."""
    added = 0
    with open_text_stream(mgi_entrez_path) as fh:
        for raw_line in fh:
            parts = raw_line.rstrip("\r\n").split("\t")
            if len(parts) < 9:
                continue
            mgi_id, status, entrez = parts[0], parts[2], parts[8].strip()
            if status != "O" or not entrez.isdigit():
                continue
            gene_id = f"NCBIGene:{entrez}"
            if gene_id not in mouse.symbols or not MGI_RE.fullmatch(mgi_id):
                continue
            if gene_id not in mouse.mgi_to_genes.get(mgi_id, ()):
                mouse.mgi_to_genes[mgi_id].add(gene_id)
                added += 1
            mouse.xrefs[gene_id].add(mgi_id)
    return added


def parse_gene2pubmed(
    gene2pubmed_path: Path,
    universes: dict[str, GeneUniverse],
) -> dict[str, dict[str, int]]:
    """Count distinct PubMed publications per protein-coding gene."""
    pmids_by_sp: dict[str, dict[str, set[str]]] = {sp: defaultdict(set) for sp in universes}
    target_prefixes = tuple(f"{tax}\t" for tax in _TAXON_TO_SPECIES)

    with open_text_stream(gene2pubmed_path) as fh:
        for raw_line in fh:
            if raw_line.startswith("#") or not raw_line.startswith(target_prefixes):
                continue
            parts = raw_line.rstrip("\r\n").split("\t")
            if len(parts) < 3:
                continue
            sp = _TAXON_TO_SPECIES[parts[0]]
            gene_id = f"NCBIGene:{parts[1]}"
            if gene_id in universes[sp].symbols and parts[2]:
                pmids_by_sp[sp][gene_id].add(parts[2])

    return {
        sp: {gid: len(pmids) for gid, pmids in sp_map.items()} for sp, sp_map in pmids_by_sp.items()
    }


def parse_gene2go(
    gene2go_path: Path,
    universes: dict[str, GeneUniverse],
    go_obo: OntologyGraph,
) -> tuple[
    dict[str, dict[str, tuple[str, str]]],
    dict[str, list[tuple[str, str, str, str]]],
]:
    """Parse ``gene2go.gz`` with strict anti-leakage filtering (no ``NOT``/``IEA``/``IMP``/etc.)."""
    target_prefixes = tuple(f"{tax}\t" for tax in _TAXON_TO_SPECIES)
    agg: dict[str, dict[tuple[str, str], tuple[str, set[str], set[str]]]] = {
        sp: {} for sp in universes
    }

    with open_text_stream(gene2go_path) as fh:
        for raw_line in fh:
            if raw_line.startswith("#") or not raw_line.startswith(target_prefixes):
                continue
            parts = raw_line.rstrip("\r\n").split("\t")
            if len(parts) < 8:
                continue
            sp = _TAXON_TO_SPECIES[parts[0]]
            gene_id = f"NCBIGene:{parts[1]}"
            if gene_id not in universes[sp].symbols:
                continue

            evidence = parts[3].strip()
            if evidence in FORBIDDEN_GO_EVIDENCE_CODES or evidence not in ALLOWED_GO_EVIDENCE_CODES:
                continue

            qualifier = parts[4]
            if qualifier and "NOT" in qualifier.replace("|", " ").split():
                continue

            go_id = go_obo.resolve_id(parts[2].strip())
            if go_id is None:
                continue

            ns = go_obo.namespaces.get(go_id, "")
            aspect = _GO_NS_TO_ASPECT.get(ns) or _GO_CAT_TO_ASPECT.get(parts[7].strip(), "")
            if not aspect:
                continue

            key = (gene_id, go_id)
            entry = agg[sp].get(key)
            if entry is None:
                entry = (aspect, set(), set())
                agg[sp][key] = entry
            entry[1].add(evidence)

            pubmed_col = parts[6].strip()
            if pubmed_col and pubmed_col != "-":
                for pmid in pubmed_col.split("|"):
                    if pmid and pmid != "-":
                        entry[2].add(pmid)

    active_nodes: dict[str, dict[str, tuple[str, str]]] = {sp: {} for sp in universes}
    edges: dict[str, list[tuple[str, str, str, str]]] = {}
    for sp, sp_agg in agg.items():
        rows: list[tuple[str, str, str, str]] = []
        for (gene_id, go_id), (aspect, evs, pmids) in sorted(sp_agg.items()):
            active_nodes[sp][go_id] = (go_obo.terms[go_id], aspect)
            rows.append((gene_id, go_id, fmt_pipe(evs), str(len(pmids))))
        edges[sp] = rows

    return active_nodes, edges
