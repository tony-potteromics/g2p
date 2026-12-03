"""Source registry loader mapping ``resources/sources.yaml`` to local paths."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import yaml

from g2p.contract import SourceInfo


@dataclass(frozen=True)
class SourcePaths:
    """Resolved input file paths and source versions for ``build_snapshot``."""

    gene_info: Path
    gene2go: Path
    gene2pubmed: Path
    biogrid_zip: Path
    alliance_orthology: Path
    bgee_human: Path
    bgee_mouse: Path
    reactome_ncbi: Path
    reactome_pathways: Path
    gnomad_constraints: Path
    hpo_genes_to_phenotype: Path
    hp_obo: Path
    impc_assertions: Path
    impc_completeness: Path
    mgi_gene_pheno: Path
    mgi_entrez_gene: Path
    go_obo: Path
    mp_obo: Path
    uberon_obo: Path
    hp2mp: Path
    source_versions: tuple[SourceInfo, ...]


def resolve_source_paths(
    repo_root: Path | str,
    sources_yaml: Path | str | None = None,
) -> SourcePaths:
    """Load ``resources/sources.yaml`` and verify all required ETL input paths exist."""
    root = Path(repo_root).resolve()
    yaml_path = (
        Path(sources_yaml) if sources_yaml is not None else root / "resources" / "sources.yaml"
    )
    data = yaml.safe_load(yaml_path.read_text(encoding="utf-8"))

    by_id_and_name: dict[tuple[str, str], Path] = {}
    versions: list[SourceInfo] = []
    for src in data["sources"]:
        src_id = str(src["id"])
        src_ver = str(src["version"])
        versions.append(SourceInfo(id=src_id, version=src_ver))
        for file_entry in src["files"]:
            rel_path = Path(file_entry["path"])
            full_path = rel_path if rel_path.is_absolute() else (root / rel_path)
            by_id_and_name[(src_id, rel_path.name)] = full_path

    def need(src_id: str, filename: str) -> Path:
        path = by_id_and_name.get((src_id, filename))
        if path is None:
            raise KeyError(f"Missing ({src_id}, {filename}) in {yaml_path}")
        if not path.is_file():
            raise FileNotFoundError(f"Required ETL source file not found: {path}")
        return path

    return SourcePaths(
        gene_info=need("ncbi_gene", "gene_info.gz"),
        gene2go=need("ncbi_gene", "gene2go.gz"),
        gene2pubmed=need("ncbi_gene", "gene2pubmed.gz"),
        biogrid_zip=need("biogrid", "BIOGRID-ALL-5.0.256.tab3.zip"),
        alliance_orthology=need("alliance_orthology", "ORTHOLOGY-ALLIANCE_TSV_COMBINED.tsv.gz"),
        bgee_human=need("bgee", "Homo_sapiens_expr_advanced_all_conditions.tsv.gz"),
        bgee_mouse=need("bgee", "Mus_musculus_expr_advanced_all_conditions.tsv.gz"),
        reactome_ncbi=need("reactome", "NCBI2Reactome.txt"),
        reactome_pathways=need("reactome", "ReactomePathways.txt"),
        gnomad_constraints=need("gnomad", "gnomad.v4.1.constraint_metrics.tsv"),
        hpo_genes_to_phenotype=need("hpo", "genes_to_phenotype.txt"),
        hp_obo=need("hpo", "hp.obo"),
        impc_assertions=need("impc", "genotype-phenotype-assertions-IMPC.csv.gz"),
        impc_completeness=need("impc", "procedureCompletenessAndPhenotypeHits.csv.gz"),
        mgi_gene_pheno=need("mgi", "MGI_GenePheno.rpt"),
        mgi_entrez_gene=need("mgi", "MGI_EntrezGene.rpt"),
        go_obo=need("ontologies", "go-basic.obo"),
        mp_obo=need("ontologies", "mp.obo"),
        uberon_obo=need("ontologies", "uberon-basic.obo"),
        hp2mp=need("hp2mp_mapping", "HP2MP.tsv"),
        source_versions=tuple(versions),
    )
