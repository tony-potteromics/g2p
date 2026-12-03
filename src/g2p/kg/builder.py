"""End-to-end snapshot v1 assembly pipeline for ``g2p.kg``."""

from __future__ import annotations

import shutil
import subprocess
import sys
import time
from datetime import UTC, datetime
from pathlib import Path

from g2p.contract import (
    CLASSES_COLUMNS,
    EDGE_COLUMNS,
    LABELS_COLUMNS,
    NODE_COLUMNS,
    ORTHOLOGS_COLUMNS,
    SCHEMA_VERSION,
    SPECIES,
    SPECIES_TAXON,
    Manifest,
    Snapshot,
    build_manifest_files,
    load_snapshot,
)
from g2p.kg._io import fmt_bool, fmt_opt_float, fmt_opt_int, fmt_pipe, write_tsv
from g2p.kg.obo import load_obo
from g2p.kg.parsers.alliance import GeneOrthologyStats, parse_alliance_orthologs
from g2p.kg.parsers.bgee import parse_bgee_species
from g2p.kg.parsers.biogrid import parse_biogrid
from g2p.kg.parsers.gnomad import GnomadMetrics, parse_gnomad_constraints
from g2p.kg.parsers.ncbi import (
    GeneUniverse,
    parse_gene2go,
    parse_gene2pubmed,
    parse_gene_info,
    supplement_mgi_mappings,
)
from g2p.kg.parsers.phenotypes import (
    ImpcGeneSummary,
    build_phenotype_classes,
    parse_hpo_labels,
    parse_impc_annotations,
    parse_mgi_labels,
)
from g2p.kg.parsers.reactome import parse_reactome
from g2p.kg.sources import SourcePaths, resolve_source_paths


def _log(message: str) -> None:
    print(f"[g2p.kg] {message}", file=sys.stderr, flush=True)


def _detect_git_commit(repo_root: Path) -> str:
    try:
        res = subprocess.run(
            ["git", "-C", str(repo_root), "rev-parse", "--short", "HEAD"],
            capture_output=True,
            text=True,
            check=True,
        )
        sha = res.stdout.strip()
        return sha or "unknown"
    except (OSError, subprocess.CalledProcessError):
        return "unknown"


def _clean_snapshot_dir(out_dir: Path) -> None:
    """Remove stale snapshot subtrees before writing so layout changes never leave leftovers."""
    manifest_file = out_dir / "manifest.json"
    if manifest_file.exists():
        manifest_file.unlink()
    for subdir in ("cross_species", *SPECIES):
        target = out_dir / subdir
        if target.exists():
            shutil.rmtree(target)


def _build_gene_node_rows(
    species: str,
    universe: GeneUniverse,
    orth_stats: dict[str, GeneOrthologyStats],
    pubmed_counts: dict[str, int],
    gnomad: dict[str, GnomadMetrics],
    impc_summaries: dict[str, ImpcGeneSummary],
) -> list[tuple[str, ...]]:
    rows: list[tuple[str, ...]] = []
    for gene_id in sorted(universe.symbols):
        symbol = universe.symbols[gene_id]
        xrefs = fmt_pipe(universe.xrefs.get(gene_id, ()))
        o = orth_stats[gene_id]
        n_pub = pubmed_counts.get(gene_id, 0)
        if species == "human":
            gm = gnomad.get(gene_id)
            rows.append(
                (
                    gene_id,
                    symbol,
                    xrefs,
                    fmt_opt_int(gm.cds_length if gm else None),
                    fmt_opt_int(gm.num_coding_exons if gm else None),
                    fmt_bool(o.has_ortholog),
                    o.orthology_type,
                    str(o.n_orthologs),
                    str(o.n_in_paralogs),
                    fmt_opt_float(gm.gnomad_pli if gm else None),
                    fmt_opt_float(gm.gnomad_loeuf if gm else None),
                    fmt_opt_float(gm.gnomad_lof_oe if gm else None),
                    fmt_opt_float(gm.gnomad_mis_oe if gm else None),
                    fmt_opt_float(gm.gnomad_mis_z if gm else None),
                    fmt_opt_float(gm.gnomad_syn_z if gm else None),
                    "",
                    str(n_pub),
                    "",
                    "",
                    "",
                )
            )
        else:
            impc = impc_summaries[gene_id]
            rows.append(
                (
                    gene_id,
                    symbol,
                    xrefs,
                    "",
                    "",
                    fmt_bool(o.has_ortholog),
                    o.orthology_type,
                    str(o.n_orthologs),
                    str(o.n_in_paralogs),
                    "",
                    "",
                    "",
                    "",
                    "",
                    "",
                    impc.impc_viability,
                    str(n_pub),
                    impc.impc_status,
                    str(impc.impc_n_procedures_successful),
                    str(impc.impc_n_top_mp_assayed),
                )
            )
    return rows


def build_snapshot(
    output_dir: Path | str,
    *,
    repo_root: Path | str | None = None,
    sources: SourcePaths | None = None,
    snapshot_id: str = "g2p-v1",
    created_at: str | None = None,
    git_commit: str | None = None,
) -> Snapshot:
    """Build and contract-validate a complete human+mouse snapshot in ``output_dir``."""
    t_total = time.monotonic()
    root = Path(repo_root).resolve() if repo_root is not None else Path.cwd().resolve()
    src = sources if sources is not None else resolve_source_paths(root)
    out_dir = Path(output_dir).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)

    _log("Loading OBO ontologies (GO, MP, HPO, UBERON)...")
    t0 = time.monotonic()
    go_obo = load_obo(src.go_obo)
    mp_obo = load_obo(src.mp_obo)
    hp_obo = load_obo(src.hp_obo)
    uberon_obo = load_obo(src.uberon_obo)
    _log(
        f"Loaded ontologies in {time.monotonic() - t0:.1f}s "
        f"(GO={len(go_obo.terms)}, MP={len(mp_obo.terms)}, "
        f"HP={len(hp_obo.terms)}, UBERON={len(uberon_obo.terms)})"
    )

    _log("Parsing NCBI gene_info & MGI_EntrezGene...")
    t0 = time.monotonic()
    universes = parse_gene_info(src.gene_info)
    added_mgi = supplement_mgi_mappings(universes["mouse"], src.mgi_entrez_gene)
    _log(
        f"Gene universes ready in {time.monotonic() - t0:.1f}s "
        f"(human={len(universes['human'].symbols)}, mouse={len(universes['mouse'].symbols)}, "
        f"+{added_mgi} supplemented MGI links)"
    )

    _log("Parsing gene2pubmed...")
    t0 = time.monotonic()
    pubmed_counts = parse_gene2pubmed(src.gene2pubmed, universes)
    _log(f"Parsed gene2pubmed in {time.monotonic() - t0:.1f}s")

    _log("Parsing gene2go (filtering NOT and IEA/ND/IMP/IGI/HMP/HGI)...")
    t0 = time.monotonic()
    go_nodes, go_edges = parse_gene2go(src.gene2go, universes, go_obo)
    _log(
        f"Parsed gene2go in {time.monotonic() - t0:.1f}s "
        f"(human_edges={len(go_edges['human'])}, mouse_edges={len(go_edges['mouse'])})"
    )

    _log("Parsing BioGRID physical interactions & Swiss-Prot xrefs...")
    t0 = time.monotonic()
    ppi_edges, uniprot_xrefs = parse_biogrid(src.biogrid_zip, universes)
    for sp, gene_map in uniprot_xrefs.items():
        for gene_id, up_set in gene_map.items():
            universes[sp].xrefs[gene_id].update(up_set)
    _log(
        f"Parsed BioGRID in {time.monotonic() - t0:.1f}s "
        f"(human_edges={len(ppi_edges['human'])}, mouse_edges={len(ppi_edges['mouse'])})"
    )

    _log("Parsing Reactome pathways...")
    t0 = time.monotonic()
    pathway_nodes, pathway_edges = parse_reactome(
        src.reactome_ncbi, src.reactome_pathways, universes
    )
    _log(
        f"Parsed Reactome in {time.monotonic() - t0:.1f}s "
        f"(human_edges={len(pathway_edges['human'])}, mouse_edges={len(pathway_edges['mouse'])})"
    )

    _log("Streaming Bgee expression calls (human & mouse)...")
    t0 = time.monotonic()
    tissue_nodes: dict[str, dict[str, str]] = {}
    expr_edges: dict[str, list[tuple[str, str, str, str, str]]] = {}
    tissue_nodes["human"], expr_edges["human"] = parse_bgee_species(
        src.bgee_human, universes["human"], uberon_obo
    )
    tissue_nodes["mouse"], expr_edges["mouse"] = parse_bgee_species(
        src.bgee_mouse, universes["mouse"], uberon_obo
    )
    _log(
        f"Parsed Bgee in {time.monotonic() - t0:.1f}s "
        f"(human_edges={len(expr_edges['human'])}, mouse_edges={len(expr_edges['mouse'])})"
    )

    _log("Parsing Alliance orthology...")
    t0 = time.monotonic()
    orthology = parse_alliance_orthologs(
        src.alliance_orthology, universes["human"], universes["mouse"]
    )
    _log(f"Parsed Alliance orthology in {time.monotonic() - t0:.1f}s (pairs={len(orthology.rows)})")

    _log("Parsing gnomAD constraint metrics...")
    t0 = time.monotonic()
    gnomad = parse_gnomad_constraints(src.gnomad_constraints, universes["human"])
    _log(f"Parsed gnomAD in {time.monotonic() - t0:.1f}s (matched_genes={len(gnomad)})")

    _log("Building cross-species phenotype classes & HPO/IMPC/MGI labels...")
    t0 = time.monotonic()
    class_rows, hp_root_to_mps = build_phenotype_classes(src.hp2mp, hp_obo, mp_obo)
    valid_class_ids = frozenset(row[0] for row in class_rows)
    human_labels = parse_hpo_labels(
        src.hpo_genes_to_phenotype, universes["human"], hp_obo, hp_root_to_mps
    )
    impc_res = parse_impc_annotations(
        src.impc_assertions,
        src.impc_completeness,
        universes["mouse"],
        mp_obo,
        valid_class_ids,
    )
    mgi_labels = parse_mgi_labels(src.mgi_gene_pheno, universes["mouse"], mp_obo, valid_class_ids)
    mouse_labels = sorted(impc_res.labels + mgi_labels, key=lambda r: (r[0], r[1], r[3]))
    _log(
        f"Built phenotype classes & labels in {time.monotonic() - t0:.1f}s "
        f"(classes={len(class_rows)}, human_labels={len(human_labels)}, "
        f"mouse_labels={len(mouse_labels)})"
    )

    _log(f"Writing snapshot TSV files to {out_dir}...")
    _clean_snapshot_dir(out_dir)
    write_tsv(out_dir / "cross_species" / "classes.tsv", CLASSES_COLUMNS, class_rows)
    write_tsv(out_dir / "cross_species" / "orthologs.tsv", ORTHOLOGS_COLUMNS, orthology.rows)

    labels_by_species = {"human": human_labels, "mouse": mouse_labels}
    for sp in SPECIES:
        sp_dir = out_dir / sp
        gene_rows = _build_gene_node_rows(
            sp,
            universes[sp],
            orthology.stats[sp],
            pubmed_counts[sp],
            gnomad,
            impc_res.gene_summaries,
        )
        go_rows = [(gid, name, aspect) for gid, (name, aspect) in sorted(go_nodes[sp].items())]
        pw_rows = sorted(pathway_nodes[sp].items())
        tissue_rows = sorted(tissue_nodes[sp].items())

        write_tsv(sp_dir / "nodes" / "gene.tsv", NODE_COLUMNS["gene"], gene_rows)
        write_tsv(sp_dir / "nodes" / "go_term.tsv", NODE_COLUMNS["go_term"], go_rows)
        write_tsv(sp_dir / "nodes" / "pathway.tsv", NODE_COLUMNS["pathway"], pw_rows)
        write_tsv(sp_dir / "nodes" / "tissue.tsv", NODE_COLUMNS["tissue"], tissue_rows)
        write_tsv(sp_dir / "labels.tsv", LABELS_COLUMNS, labels_by_species[sp])

        write_tsv(
            sp_dir / "edges" / "gene_interacts_with_gene.tsv",
            EDGE_COLUMNS["gene_interacts_with_gene"],
            ppi_edges[sp],
        )
        write_tsv(
            sp_dir / "edges" / "gene_has_go_term.tsv",
            EDGE_COLUMNS["gene_has_go_term"],
            go_edges[sp],
        )
        write_tsv(
            sp_dir / "edges" / "gene_in_pathway.tsv",
            EDGE_COLUMNS["gene_in_pathway"],
            pathway_edges[sp],
        )
        write_tsv(
            sp_dir / "edges" / "gene_expressed_in_tissue.tsv",
            EDGE_COLUMNS["gene_expressed_in_tissue"],
            expr_edges[sp],
        )

    manifest = Manifest(
        schema_version=SCHEMA_VERSION,
        snapshot_id=snapshot_id,
        created_at=created_at or datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ"),
        git_commit=git_commit or _detect_git_commit(root),
        species=("human", "mouse"),
        taxon_ids=SPECIES_TAXON,
        sources=list(src.source_versions),
        files=build_manifest_files(out_dir),
    )
    (out_dir / "manifest.json").write_text(
        manifest.model_dump_json(indent=2) + "\n", encoding="utf-8"
    )

    _log("Validating generated snapshot against g2p.contract...")
    snapshot = load_snapshot(out_dir, validate=True)
    _log(f"Snapshot {snapshot_id} built and validated in {time.monotonic() - t_total:.1f}s")
    return snapshot
