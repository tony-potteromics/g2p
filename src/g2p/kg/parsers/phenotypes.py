"""Phenotype class mapping (HP2MP) and HPO / IMPC / MGI label & viability parsers."""

from __future__ import annotations

import csv
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path

from g2p.contract.schema import HP_RE, MP_RE
from g2p.kg._io import fmt_bool, fmt_pipe, open_text_stream
from g2p.kg.obo import OntologyGraph
from g2p.kg.parsers.ncbi import GeneUniverse

_VIABILITY_CLASS_ID = "MP:0010768"

_LETHAL_MP_TERMS: frozenset[str] = frozenset(
    {
        "MP:0011100",  # preweaning lethality, complete penetrance
        "MP:0013292",  # embryonic lethality prior to organogenesis
        "MP:0013293",  # embryonic lethality prior to tooth bud stage
        "MP:0013294",  # prenatal lethality prior to heart atrial septation
        "MP:0002080",  # prenatal lethality
    }
)
_SUBVIABLE_MP_TERM = "MP:0011110"  # preweaning lethality, incomplete penetrance
_VIABILITY_PROC_MARKERS = ("_VIA_", "_EVL_", "_EVM_", "_EVO_", "_EVP_")


@dataclass(frozen=True)
class ImpcGeneSummary:
    """Per-gene IMPC phenotyping completeness and viability classification."""

    impc_status: str
    impc_n_procedures_successful: int
    impc_n_top_mp_assayed: int
    impc_viability: str


@dataclass(frozen=True)
class ImpcResult:
    """Aggregated IMPC labels (positive + tested_negative) and gene feature summaries."""

    labels: list[tuple[str, str, str, str, str, str]]
    gene_summaries: dict[str, ImpcGeneSummary]


def build_phenotype_classes(
    hp2mp_path: Path,
    hp_obo: OntologyGraph,
    mp_obo: OntologyGraph,
) -> tuple[list[tuple[str, str, str, str]], dict[str, set[str]]]:
    """Build ``cross_species/classes.tsv`` handling inverted ``HP2MP.tsv`` mapping direction."""
    mp_to_hps: dict[str, set[str]] = defaultdict(set)
    hp_root_to_mps: dict[str, set[str]] = defaultdict(set)

    with open_text_stream(hp2mp_path) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            mp_id = mp_obo.resolve_id(row["subject_id"].strip())
            hp_id = hp_obo.resolve_id(row["object_id"].strip())
            if mp_id is None or not MP_RE.fullmatch(mp_id):
                raise ValueError(f"Unresolvable MP class in {hp2mp_path}: {row['subject_id']!r}")
            if hp_id is None or not HP_RE.fullmatch(hp_id):
                raise ValueError(f"Unresolvable HP root in {hp2mp_path}: {row['object_id']!r}")
            mp_to_hps[mp_id].add(hp_id)
            hp_root_to_mps[hp_id].add(mp_id)

    rows: list[tuple[str, str, str, str]] = []
    for mp_id, hp_roots in sorted(mp_to_hps.items()):
        rows.append(
            (
                mp_id,
                mp_obo.terms[mp_id],
                fmt_pipe(hp_roots),
                fmt_bool(mp_id == _VIABILITY_CLASS_ID),
            )
        )
    return rows, hp_root_to_mps


def parse_hpo_labels(
    hpo_path: Path,
    human: GeneUniverse,
    hp_obo: OntologyGraph,
    hp_root_to_mps: dict[str, set[str]],
) -> list[tuple[str, str, str, str, str, str]]:
    """Map human HPO gene annotations upward to the 25 shared MP classes."""
    hp_targets = frozenset(hp_root_to_mps.keys())
    # (gene_id, class_id) -> [set[hp_term], min_dist]
    agg: dict[tuple[str, str], list[object]] = {}

    with open_text_stream(hpo_path) as fh:
        header_line = fh.readline()
        if not header_line:
            raise ValueError(f"Empty HPO genes_to_phenotype file: {hpo_path}")
        cols = header_line.rstrip("\r\n").split("\t")
        idx = {name: i for i, name in enumerate(cols)}
        i_gid = idx["ncbi_gene_id"]
        i_hp = idx["hpo_id"]

        for raw_line in fh:
            if raw_line.startswith("#"):
                continue
            parts = raw_line.rstrip("\r\n").split("\t")
            if len(parts) <= max(i_gid, i_hp):
                continue
            raw_gid = parts[i_gid].strip()
            if not raw_gid.isdigit():
                continue
            gene_id = f"NCBIGene:{raw_gid}"
            if gene_id not in human.symbols:
                continue

            hp_id = hp_obo.resolve_id(parts[i_hp].strip())
            if hp_id is None or not HP_RE.fullmatch(hp_id):
                continue

            root_dists = hp_obo.shortest_ancestors(hp_id, hp_targets)
            if not root_dists:
                continue

            mp_best_dist: dict[str, int] = {}
            for root_hp, dist in root_dists.items():
                for mp_id in hp_root_to_mps[root_hp]:
                    prev = mp_best_dist.get(mp_id)
                    if prev is None or dist < prev:
                        mp_best_dist[mp_id] = dist

            for mp_id, dist in mp_best_dist.items():
                lkey = (gene_id, mp_id)
                cur = agg.get(lkey)
                if cur is None:
                    agg[lkey] = [{hp_id}, dist]
                else:
                    terms_set = cur[0]
                    assert isinstance(terms_set, set)
                    terms_set.add(hp_id)
                    assert isinstance(cur[1], int)
                    if dist < cur[1]:
                        cur[1] = dist

    rows: list[tuple[str, str, str, str, str, str]] = []
    for (gene_id, class_id), (terms, min_dist) in sorted(agg.items()):
        assert isinstance(terms, set)
        rows.append((gene_id, class_id, "positive", "HPO", fmt_pipe(terms), str(min_dist)))
    return rows


def parse_impc_annotations(
    assertions_path: Path,
    completeness_path: Path,
    mouse: GeneUniverse,
    mp_obo: OntologyGraph,
    valid_class_ids: frozenset[str],
) -> ImpcResult:
    """Parse IMPC significant assertions, procedure completeness, viability, and negatives."""
    phenotyped_genes: set[str] = set()
    viability_terms: dict[str, set[str]] = defaultdict(set)
    successful_procs: dict[str, set[str]] = defaultdict(set)
    assayed_top_mps: dict[str, set[str]] = defaultdict(set)
    pos_agg: dict[tuple[str, str], list[object]] = {}

    with open_text_stream(assertions_path) as fh:
        for row in csv.DictReader(fh):
            gene_id = mouse.resolve_mgi(
                row["marker_accession_id"].strip(),
                symbol_hint=row["marker_symbol"].strip(),
            )
            if gene_id is None:
                continue
            phenotyped_genes.add(gene_id)

            raw_mp = row["mp_term_id"].strip()
            if not raw_mp.startswith("MP:"):
                continue  # e.g. MPATH:* histopathology terms
            mp_id = mp_obo.resolve_id(raw_mp)
            if mp_id is None or not MP_RE.fullmatch(mp_id):
                continue

            if mp_id in _LETHAL_MP_TERMS or mp_id == _SUBVIABLE_MP_TERM:
                viability_terms[gene_id].add(mp_id)

            class_dists = mp_obo.shortest_ancestors(mp_id, valid_class_ids)
            for class_id, dist in class_dists.items():
                lkey = (gene_id, class_id)
                cur = pos_agg.get(lkey)
                if cur is None:
                    pos_agg[lkey] = [{mp_id}, dist]
                else:
                    terms_set = cur[0]
                    assert isinstance(terms_set, set)
                    terms_set.add(mp_id)
                    assert isinstance(cur[1], int)
                    if dist < cur[1]:
                        cur[1] = dist

    with open_text_stream(completeness_path) as fh:
        for row in csv.DictReader(fh):
            gene_id = mouse.resolve_mgi(
                row["Gene Accession Id"].strip(),
                symbol_hint=row["Gene Symbol"].strip(),
            )
            if gene_id is None:
                continue
            phenotyped_genes.add(gene_id)

            procs_raw = row["Procedure Stable Id: Successful"].strip()
            if procs_raw and procs_raw != "None":
                for proc in procs_raw.split("|"):
                    proc = proc.strip()
                    if proc and proc != "None":
                        successful_procs[gene_id].add(proc)

            mps_raw = row["Top-level MP Accession Id: Successful"].strip()
            if mps_raw and mps_raw != "None":
                for raw_mp in mps_raw.split("|"):
                    raw_mp = raw_mp.strip()
                    if not raw_mp or raw_mp == "None":
                        continue
                    mp_id = mp_obo.resolve_id(raw_mp)
                    if mp_id is not None and MP_RE.fullmatch(mp_id):
                        assayed_top_mps[gene_id].add(mp_id)

    labels_map: dict[tuple[str, str], tuple[str, str, str, str, str, str]] = {}
    for (gene_id, class_id), (terms, min_dist) in pos_agg.items():
        assert isinstance(terms, set)
        labels_map[(gene_id, class_id)] = (
            gene_id,
            class_id,
            "positive",
            "IMPC",
            fmt_pipe(terms),
            str(min_dist),
        )

    for gene_id in phenotyped_genes:
        assayed_valid = assayed_top_mps.get(gene_id, set()) & valid_class_ids
        for class_id in assayed_valid:
            lkey = (gene_id, class_id)
            if lkey not in labels_map:
                labels_map[lkey] = (
                    gene_id,
                    class_id,
                    "tested_negative",
                    "IMPC",
                    "",
                    "",
                )

    gene_summaries: dict[str, ImpcGeneSummary] = {}
    for gene_id in mouse.symbols:
        if gene_id not in phenotyped_genes:
            gene_summaries[gene_id] = ImpcGeneSummary(
                impc_status="not_phenotyped",
                impc_n_procedures_successful=0,
                impc_n_top_mp_assayed=0,
                impc_viability="",
            )
            continue

        vterms = viability_terms.get(gene_id, set())
        procs = successful_procs.get(gene_id, set())
        if vterms & _LETHAL_MP_TERMS:
            viab = "lethal"
        elif _SUBVIABLE_MP_TERM in vterms:
            viab = "subviable"
        elif any(marker in proc for proc in procs for marker in _VIABILITY_PROC_MARKERS):
            viab = "viable"
        else:
            viab = ""

        gene_summaries[gene_id] = ImpcGeneSummary(
            impc_status="phenotyped",
            impc_n_procedures_successful=len(procs),
            impc_n_top_mp_assayed=len(assayed_top_mps.get(gene_id, set())),
            impc_viability=viab,
        )

    labels = [labels_map[k] for k in sorted(labels_map)]
    return ImpcResult(labels=labels, gene_summaries=gene_summaries)


def parse_mgi_labels(
    mgi_gene_pheno_path: Path,
    mouse: GeneUniverse,
    mp_obo: OntologyGraph,
    valid_class_ids: frozenset[str],
) -> list[tuple[str, str, str, str, str, str]]:
    """Parse literature-curated MGI genotype-phenotype assertions into ``MGI`` labels."""
    agg: dict[tuple[str, str], list[object]] = {}

    with open_text_stream(mgi_gene_pheno_path) as fh:
        for raw_line in fh:
            parts = raw_line.rstrip("\r\n").split("\t")
            if len(parts) < 7:
                continue
            mgi_marker = parts[6].strip()
            if not mgi_marker or "|" in mgi_marker or "," in mgi_marker:
                continue  # skip multi-locus genotypes
            gene_id = mouse.resolve_mgi(mgi_marker)
            if gene_id is None:
                continue

            mp_id = mp_obo.resolve_id(parts[4].strip())
            if mp_id is None or not MP_RE.fullmatch(mp_id):
                continue

            class_dists = mp_obo.shortest_ancestors(mp_id, valid_class_ids)
            for class_id, dist in class_dists.items():
                lkey = (gene_id, class_id)
                cur = agg.get(lkey)
                if cur is None:
                    agg[lkey] = [{mp_id}, dist]
                else:
                    terms_set = cur[0]
                    assert isinstance(terms_set, set)
                    terms_set.add(mp_id)
                    assert isinstance(cur[1], int)
                    if dist < cur[1]:
                        cur[1] = dist

    rows: list[tuple[str, str, str, str, str, str]] = []
    for (gene_id, class_id), (terms, min_dist) in sorted(agg.items()):
        assert isinstance(terms, set)
        rows.append((gene_id, class_id, "positive", "MGI", fmt_pipe(terms), str(min_dist)))
    return rows
