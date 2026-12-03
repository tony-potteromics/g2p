"""End-to-end synthetic ETL tests and deterministic rebuild checks for ``g2p.kg``."""

from __future__ import annotations

import gzip
import json
import zipfile
from pathlib import Path

from g2p.contract import SourceInfo, validate_snapshot
from g2p.kg import SourcePaths, build_snapshot
from g2p.kg.__main__ import main as kg_cli


def _write_gz(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt", encoding="utf-8", newline="\n") as fh:
        fh.write(text)


def _write_txt(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


def _create_synthetic_sources(raw_root: Path) -> SourcePaths:
    # 1. OBO ontologies (with alt_id, obsolete, and is_a hierarchy)
    go_obo = raw_root / "ontologies" / "go-basic.obo"
    _write_txt(
        go_obo,
        "format-version: 1.2\ndata-version: releases/2026-07-26\n\n"
        "[Term]\nid: GO:0005634\nname: nucleus\nnamespace: cellular_component\n"
        "alt_id: GO:0005635\n\n"
        "[Term]\nid: GO:0006915\nname: apoptotic process\nnamespace: biological_process\n\n"
        "[Term]\nid: GO:0099999\nname: old term\nnamespace: molecular_function\n"
        "is_obsolete: true\n",
    )

    mp_obo = raw_root / "ontologies" / "mp.obo"
    _write_txt(
        mp_obo,
        "format-version: 1.2\ndata-version: releases/2026-11-18/mp.obo\n\n"
        "[Term]\nid: MP:0000001\nname: mammalian phenotype\n\n"
        "[Term]\nid: MP:0003631\nname: nervous system phenotype\nis_a: MP:0000001 ! root\n\n"
        "[Term]\nid: MP:0005385\nname: cardiovascular system phenotype\nis_a: MP:0000001 ! root\n\n"
        "[Term]\nid: MP:0010768\nname: mortality/aging\nis_a: MP:0000001 ! root\n\n"
        "[Term]\nid: MP:0011100\nname: preweaning lethality, complete penetrance\n"
        "is_a: MP:0010768 ! mortality/aging\n\n"
        "[Term]\nid: MP:0001626_child\nname: synthetic\n",
    )
    # Fix clean MP child term with valid MP:\d{7} ID
    _write_txt(
        mp_obo,
        "format-version: 1.2\ndata-version: releases/2026-11-18/mp.obo\n\n"
        "[Term]\nid: MP:0000001\nname: mammalian phenotype\n\n"
        "[Term]\nid: MP:0003631\nname: nervous system phenotype\nis_a: MP:0000001 ! root\n\n"
        "[Term]\nid: MP:0003632\nname: abnormal nervous system morphology\n"
        "is_a: MP:0003631 ! nervous system phenotype\n\n"
        "[Term]\nid: MP:0005385\nname: cardiovascular system phenotype\nis_a: MP:0000001 ! root\n\n"
        "[Term]\nid: MP:0010768\nname: mortality/aging\nis_a: MP:0000001 ! root\n\n"
        "[Term]\nid: MP:0011100\nname: preweaning lethality, complete penetrance\n"
        "is_a: MP:0010768 ! mortality/aging\n",
    )

    hp_obo = raw_root / "hpo" / "hp.obo"
    _write_txt(
        hp_obo,
        "format-version: 1.2\ndata-version: hp/releases/2026-09-01\n\n"
        "[Term]\nid: HP:0000118\nname: Phenotypic abnormality\n\n"
        "[Term]\nid: HP:0000707\nname: Abnormality of the nervous system\n"
        "is_a: HP:0000118 ! Phenotypic abnormality\n\n"
        "[Term]\nid: HP:0001626\nname: Abnormality of the cardiovascular system\n"
        "is_a: HP:0000118 ! Phenotypic abnormality\n\n"
        "[Term]\nid: HP:0001627\nname: Abnormal heart morphology\n"
        "is_a: HP:0001626 ! Abnormality of the cardiovascular system\n\n"
        "[Term]\nid: HP:0040006\nname: Mortality/Aging\n"
        "is_a: HP:0000118 ! Phenotypic abnormality\n",
    )

    uberon_obo = raw_root / "ontologies" / "uberon-basic.obo"
    _write_txt(
        uberon_obo,
        "format-version: 1.2\ndata-version: uberon/2026-11-05\n\n"
        "[Term]\nid: UBERON:0000948\nname: heart\n\n"
        "[Term]\nid: UBERON:0000955\nname: brain\n",
    )

    # 2. HP2MP.tsv (inverted rdfs:subClassOf direction)
    hp2mp = raw_root / "resources" / "HP2MP.tsv"
    _write_txt(
        hp2mp,
        "\n".join(
            [
                "\t".join(
                    [
                        "object_id",
                        "object_label",
                        "predicate_id",
                        "confidence",
                        "subject_id",
                        "subject_label",
                        "match_type",
                        "creator_id",
                    ]
                ),
                "\t".join(
                    [
                        "HP:0000707",
                        "Abnormality of the nervous system",
                        "rdfs:subClassOf",
                        "1",
                        "MP:0003631",
                        "nervous system phenotype",
                        "semapv:Manual",
                        "orcid",
                    ]
                ),
                "\t".join(
                    [
                        "HP:0001626",
                        "Abnormality of the cardiovascular system",
                        "rdfs:subClassOf",
                        "1",
                        "MP:0005385",
                        "cardiovascular system phenotype",
                        "semapv:Manual",
                        "orcid",
                    ]
                ),
                "\t".join(
                    [
                        "HP:0040006",
                        "Mortality/Aging",
                        "skos:exactMatch",
                        "1",
                        "MP:0010768",
                        "mortality/aging",
                        "semapv:Manual",
                        "orcid",
                    ]
                ),
            ]
        )
        + "\n",
    )

    # 3. NCBI gene_info.gz + MGI_EntrezGene.rpt + gene2pubmed.gz + gene2go.gz
    gene_info = raw_root / "ncbi" / "gene_info.gz"
    _write_gz(
        gene_info,
        "\n".join(
            [
                "#tax_id\tGeneID\tSymbol\tLocusTag\tSynonyms\tdbXrefs\t"
                "chromosome\tmap_location\tdescription\ttype_of_gene",
                "9606\t1029\tCDKN2A\t-\t-\t"
                "MIM:600160|HGNC:HGNC:1787|Ensembl:ENSG00000147889\t9\t-\t-\tprotein-coding",
                "9606\t1956\tEGFR\t-\t-\t"
                "MIM:131550|HGNC:HGNC:3236|Ensembl:ENSG00000146648\t7\t-\t-\tprotein-coding",
                "9606\t50001\tREADA\t-\t-\t"
                "HGNC:HGNC:50001|Ensembl:ENSG00000999001\t1\t-\t-\tprotein-coding",
                "9606\t50002\tREADB\t-\t-\t"
                "HGNC:HGNC:50002|Ensembl:ENSG00000999001\t1\t-\t-\tprotein-coding",
                "9606\t999999\tLINC_NC\t-\t-\tHGNC:HGNC:999999\t1\t-\t-\tncRNA",
                "10090\t12578\tCdkn2a\t-\t-\t"
                "MGI:MGI:104738|Ensembl:ENSMUSG00000044303\t4\t-\t-\tprotein-coding",
                "10090\t13649\tEgfr\t-\t-\t"
                "MGI:MGI:95294|Ensembl:ENSMUSG00000020122\t11\t-\t-\tprotein-coding",
                "10090\t22059\tTrp53\t-\t-\tEnsembl:ENSMUSG00000059552\t11\t-\t-\tprotein-coding",
                "10090\t244890\tEgfr_toy2\t-\t-\t"
                "MGI:MGI:9999999|Ensembl:ENSMUSG00000099999\t11\t-\t-\tprotein-coding",
            ]
        )
        + "\n",
    )

    mgi_entrez = raw_root / "mgi" / "MGI_EntrezGene.rpt"
    _write_txt(
        mgi_entrez,
        "MGI:98834\tTrp53\tO\ttrp53\t39\t11\tGene\t\t22059\t\tprotein coding gene\n"
        "MGI:98834\tTrp53_old\tW\twithdrawn\t-999.0\t11\tGene\t\t22059\t\t\n",
    )

    gene2pubmed = raw_root / "ncbi" / "gene2pubmed.gz"
    _write_gz(
        gene2pubmed,
        "#tax_id\tGeneID\tPubMed_ID\n"
        "9606\t1029\t1001\n"
        "9606\t1029\t1001\n"  # duplicate should count once
        "9606\t1029\t1002\n"
        "10090\t12578\t2001\n",
    )

    gene2go = raw_root / "ncbi" / "gene2go.gz"
    _write_gz(
        gene2go,
        "#tax_id\tGeneID\tGO_ID\tEvidence\tQualifier\tGO_term\tPubMed\tCategory\n"
        "9606\t1029\tGO:0005635\tIDA\tlocated_in\tnucleus\t1001|1002\tComponent\n"
        "9606\t1029\tGO:0006915\tIMP\tinvolved_in\tapoptosis\t1003\tProcess\n"
        "9606\t1029\tGO:0006915\tIGI\tinvolved_in\tapoptosis\t1004\tProcess\n"
        "9606\t1029\tGO:0006915\tIEA\tinvolved_in\tapoptosis\t-\tProcess\n"
        "9606\t1029\tGO:0006915\tND\tinvolved_in\tapoptosis\t-\tProcess\n"
        "9606\t1029\tGO:0006915\tHMP\tinvolved_in\tapoptosis\t1005\tProcess\n"
        "9606\t1956\tGO:0006915\tIDA\tNOT involved_in\tapoptosis\t1006\tProcess\n"
        "9606\t1029\tGO:0099999\tIDA\tenables\told\t1007\tFunction\n"
        "10090\t12578\tGO:0005634\tISO\tlocated_in\tnucleus\t2001\tComponent\n",
    )

    # 4. BioGRID .zip
    biogrid_zip = raw_root / "biogrid" / "BIOGRID-ALL-5.0.256.tab3.zip"
    biogrid_zip.parent.mkdir(parents=True, exist_ok=True)
    header_cols = [f"col{i}" for i in range(37)]
    row1 = ["-"] * 37
    row1[1], row1[2], row1[12], row1[14], row1[15], row1[16], row1[17] = (
        "1956",
        "1029",
        "physical",
        "PUBMED:111",
        "9606",
        "9606",
        "High Throughput|Low Throughput",
    )
    row1[23], row1[26] = "P00533", "P42771|Q8N726"

    # Self-loop: excluded from edges, still attaches UniProtKB to mouse 12578
    row2 = ["-"] * 37
    row2[1], row2[2], row2[12], row2[14], row2[15], row2[16], row2[17] = (
        "12578",
        "12578",
        "physical",
        "PUBMED:222",
        "10090",
        "10090",
        "Low Throughput",
    )
    row2[23], row2[26] = "P51480", "P51480"

    # Genetic interaction: must be skipped
    row3 = ["-"] * 37
    row3[1], row3[2], row3[12], row3[14], row3[15], row3[16], row3[17] = (
        "1029",
        "1956",
        "genetic",
        "PUBMED:333",
        "9606",
        "9606",
        "Low Throughput",
    )

    # Cross-species interaction: must be skipped
    row4 = ["-"] * 37
    row4[1], row4[2], row4[12], row4[14], row4[15], row4[16], row4[17] = (
        "1029",
        "12578",
        "physical",
        "PUBMED:444",
        "9606",
        "10090",
        "Low Throughput",
    )

    with zipfile.ZipFile(biogrid_zip, "w") as zf:
        content = "\n".join(
            [
                "\t".join(header_cols),
                "\t".join(row1),
                "\t".join(row2),
                "\t".join(row3),
                "\t".join(row4),
            ]
        )
        zf.writestr("BIOGRID-ALL-5.0.256.tab3.txt", content + "\n")

    # 5. Reactome
    reactome_pw = raw_root / "reactome" / "ReactomePathways.txt"
    _write_txt(
        reactome_pw,
        "R-HSA-69278\tCell Cycle, Mitotic\tHomo sapiens\n"
        "R-MMU-69278\tCell Cycle, Mitotic\tMus musculus\n",
    )
    reactome_ncbi = raw_root / "reactome" / "NCBI2Reactome.txt"
    _write_txt(
        reactome_ncbi,
        "1029\tR-HSA-69278\turl\tCell Cycle, Mitotic\tTAS\tHomo sapiens\n"
        "12578\tR-MMU-69278\turl\tCell Cycle, Mitotic\tIEA\tMus musculus\n",
    )

    # 6. Bgee
    bgee_hdr = (
        "Gene ID\tGene name\tAnatomical entity ID\tAnatomical entity name\t"
        "Developmental stage ID\tDevelopmental stage name\tSex\tStrain\t"
        "Expression\tCall quality\tFDR\tExpression score\tExtra\n"
    )
    bgee_human = raw_root / "bgee" / "Homo_sapiens_expr_advanced_all_conditions.tsv.gz"
    _write_gz(
        bgee_human,
        bgee_hdr
        + "\n".join(
            [
                'ENSG00000146648\t"EGFR"\tUBERON:0000955\t"brain"\tS\tN\tM\tW\t'
                "present\tsilver quality\t0.02\t75.0\tx",
                'ENSG00000146648\t"EGFR"\tUBERON:0000955\t"brain"\tS\tN\tM\tW\t'
                "present\tgold quality\t0.001\t92.5\tx",
                'ENSG00000146648\t"EGFR"\tCL:0000015 ∩ UBERON:0000955\t"x"\tS\tN\tM\tW\t'
                "present\tgold quality\t0.001\t99.0\tx",
                'ENSG00000146648\t"EGFR"\tUBERON:0000948\t"heart"\tS\tN\tM\tW\t'
                "absent\tgold quality\t0.9\t10.0\tx",
                'ENSG00000999001\t"READA"\tUBERON:0000948\t"heart"\tS\tN\tM\tW\t'
                "present\tgold quality\t0.005\t80.0\tx",
                'ENSG00000999001\t"AMBIG"\tUBERON:0000955\t"brain"\tS\tN\tM\tW\t'
                "present\tgold quality\t0.005\t80.0\tx",
            ]
        )
        + "\n",
    )
    bgee_mouse = raw_root / "bgee" / "Mus_musculus_expr_advanced_all_conditions.tsv.gz"
    _write_gz(
        bgee_mouse,
        bgee_hdr + 'ENSMUSG00000020122\t"Egfr"\tUBERON:0000955\t"brain"\tS\tN\tM\tW\t'
        "present\tgold quality\t0.002\t88.1\tx\n",
    )

    # 7. Alliance orthology (symmetric rows + 1:1 and 1:many)
    alliance = raw_root / "alliance" / "ORTHOLOGY-ALLIANCE_TSV_COMBINED.tsv.gz"
    _write_gz(
        alliance,
        "\n".join(
            [
                "# Alliance test",
                "Gene1ID\tGene1Symbol\tGene1SpeciesTaxonID\tGene1SpeciesName\t"
                "Gene2ID\tGene2Symbol\tGene2SpeciesTaxonID\tGene2SpeciesName\t"
                "Algorithms\tAlgorithmsMatch\tOutOfAlgorithms\tIsBestScore\tIsBestRevScore",
                "HGNC:1787\tCDKN2A\tNCBITaxon:9606\tHomo sapiens\tMGI:104738\tCdkn2a\t"
                "NCBITaxon:10090\tMus musculus\tEnsembl Compara|OMA\t9\t10\tYes\tYes",
                "MGI:104738\tCdkn2a\tNCBITaxon:10090\tMus musculus\tHGNC:1787\tCDKN2A\t"
                "NCBITaxon:9606\tHomo sapiens\tEnsembl Compara|OMA\t9\t10\tYes\tYes",
                "HGNC:3236\tEGFR\tNCBITaxon:9606\tHomo sapiens\tMGI:95294\tEgfr\t"
                "NCBITaxon:10090\tMus musculus\tEnsembl Compara|OrthoFinder\t8\t10\tYes\tYes",
                "HGNC:3236\tEGFR\tNCBITaxon:9606\tHomo sapiens\tMGI:9999999\tEgfr_toy2\t"
                "NCBITaxon:10090\tMus musculus\tOrthoFinder\t5\t10\tNo\tYes",
            ]
        )
        + "\n",
    )

    # 8. gnomAD (NM_ row vs ENST mane_select row)
    gnomad = raw_root / "gnomad" / "gnomad.v4.1.constraint_metrics.tsv"
    _write_txt(
        gnomad,
        "gene\tgene_id\ttranscript\tcanonical\tmane_select\tlof.pLI\tlof.oe_ci.upper\t"
        "lof.oe\tmis.oe\tmis.z_score\tsyn.z_score\tcds_length\tnum_coding_exons\n"
        "CDKN2A\t1029\tNM_000077.5\ttrue\ttrue\t0.81\t0.32\t0.25\t0.76\t1.4\t-0.1\tNA\tNA\n"
        "CDKN2A\tENSG00000147889\tENST00000304494\ttrue\ttrue\t0.82\t0.31\t0.24\t0.75\t1.45\t-0.12\t471\t3\n",
    )

    # 9. HPO, IMPC, MGI phenotypes
    hpo_g2p = raw_root / "hpo" / "genes_to_phenotype.txt"
    _write_txt(
        hpo_g2p,
        "ncbi_gene_id\tgene_symbol\thpo_id\thpo_name\tfrequency\tdisease_id\n"
        "1956\tEGFR\tHP:0001627\tAbnormal heart morphology\t-\tOMIM:1\n"
        "1956\tEGFR\tHP:0001626\tAbnormality of the cardiovascular system\t-\tOMIM:2\n",
    )

    impc_assert = raw_root / "impc" / "genotype-phenotype-assertions-IMPC.csv.gz"
    _write_gz(
        impc_assert,
        "marker_accession_id,marker_symbol,procedure_stable_id,mp_term_id\n"
        "MGI:104738,Cdkn2a,IMPC_CSD_001,MP:0003632\n"
        "MGI:95294,Egfr,IMPC_VIA_001,MP:0011100\n"
        "MGI:98834,Trp53,IMPC_HIS_001,MPATH:1000\n",
    )

    impc_comp = raw_root / "impc" / "procedureCompletenessAndPhenotypeHits.csv.gz"
    _write_gz(
        impc_comp,
        '"Gene Symbol","Gene Accession Id",'
        '"Procedure Stable Id: Successful","Top-level MP Accession Id: Successful"\n'
        '"Cdkn2a","MGI:104738","IMPC_CSD_001|IMPC_VIA_001","MP:0003631|MP:0005385"\n'
        '"Egfr","MGI:95294","IMPC_VIA_001","MP:0010768|MP:0005385"\n'
        '"Trp53","MGI:98834","IMPC_HIS_001","None"\n',
    )

    mgi_pheno = raw_root / "mgi" / "MGI_GenePheno.rpt"
    _write_txt(
        mgi_pheno,
        "Cdkn2a/Cdkn2a\tCdkn2a\tMGI:1\t129\tMP:0003631\t111\tMGI:104738\tMGI:2\n"
        "Multi/Multi\tMulti\tMGI:2\t129\tMP:0005385\t112\tMGI:104738|MGI:95294\tMGI:3\n",
    )

    return SourcePaths(
        gene_info=gene_info,
        gene2go=gene2go,
        gene2pubmed=gene2pubmed,
        biogrid_zip=biogrid_zip,
        alliance_orthology=alliance,
        bgee_human=bgee_human,
        bgee_mouse=bgee_mouse,
        reactome_ncbi=reactome_ncbi,
        reactome_pathways=reactome_pw,
        gnomad_constraints=gnomad,
        hpo_genes_to_phenotype=hpo_g2p,
        hp_obo=hp_obo,
        impc_assertions=impc_assert,
        impc_completeness=impc_comp,
        mgi_gene_pheno=mgi_pheno,
        mgi_entrez_gene=mgi_entrez,
        go_obo=go_obo,
        mp_obo=mp_obo,
        uberon_obo=uberon_obo,
        hp2mp=hp2mp,
        source_versions=(SourceInfo(id="synthetic", version="1.0"),),
    )


def test_build_snapshot_synthetic_end_to_end(tmp_path: Path) -> None:
    sources = _create_synthetic_sources(tmp_path / "raw")
    out1 = tmp_path / "snap1"
    snap = build_snapshot(
        out1,
        repo_root=tmp_path,
        sources=sources,
        snapshot_id="synthetic-v1",
        created_at="2026-12-03T12:00:00Z",
        git_commit="abc1234",
    )
    assert validate_snapshot(out1, raise_on_error=True).is_valid

    # Human nodes: 4 protein-coding (999999 ncRNA excluded); CDKN2A has UniProtKB xrefs from BioGRID
    human_genes = {g.id: g for g in snap.human.load_genes()}
    assert "NCBIGene:999999" not in human_genes
    cdkn2a = human_genes["NCBIGene:1029"]
    assert {
        "Ensembl:ENSG00000147889",
        "HGNC:1787",
        "MIM:600160",
        "UniProtKB:P42771",
        "UniProtKB:Q8N726",
    }.issubset(set(cdkn2a.xrefs))

    # GO anti-leakage + alt_id resolution + aspect on nodes/go_term.tsv
    human_go = snap.human.load_edges("gene_has_go_term")
    assert len(human_go) == 1
    assert human_go[0].source_id == "NCBIGene:1029"
    assert human_go[0].target_id == "GO:0005634"
    assert human_go[0].n_publications == 2
    human_go_nodes = {g.id: g for g in snap.human.load_nodes("go_term")}
    assert human_go_nodes["GO:0005634"].aspect == "CC"  # type: ignore[union-attr]

    # BioGRID canonical undirected order & HT+LT split
    human_ppi = snap.human.load_edges("gene_interacts_with_gene")
    assert len(human_ppi) == 1
    assert (human_ppi[0].source_id, human_ppi[0].target_id) == ("NCBIGene:1029", "NCBIGene:1956")
    assert (human_ppi[0].n_low_throughput, human_ppi[0].n_high_throughput) == (1, 1)
    assert len(snap.mouse.load_edges("gene_interacts_with_gene")) == 0  # self-loop skipped
    mouse_genes = {g.id: g for g in snap.mouse.load_genes()}
    assert "UniProtKB:P51480" in mouse_genes["NCBIGene:12578"].xrefs
    assert "MGI:98834" in mouse_genes["NCBIGene:22059"].xrefs  # supplemented from MGI_EntrezGene

    # Bgee aggregation + readthrough disambiguation
    human_expr = {
        (e.source_id, e.target_id): e for e in snap.human.load_edges("gene_expressed_in_tissue")
    }
    assert len(human_expr) == 2
    egfr_brain = human_expr[("NCBIGene:1956", "UBERON:0000955")]
    assert egfr_brain.best_call_quality == "gold quality"
    assert egfr_brain.max_expression_score == 92.5
    assert egfr_brain.min_fdr == 0.001
    assert ("NCBIGene:50001", "UBERON:0000948") in human_expr  # symbol hint disambiguated READA

    # gnomAD ENST preference + gene2pubmed deduplication (stored directly on nodes/gene.tsv)
    assert cdkn2a.cds_length == 471
    assert cdkn2a.num_coding_exons == 3
    assert cdkn2a.n_pubmed == 2
    assert human_genes["NCBIGene:1956"].orthology_type == "1:many"
    assert human_genes["NCBIGene:1956"].n_orthologs == 2

    # HPO min_distance via inverted HP2MP.tsv (both HP:0001626 d=0 and HP:0001627 d=1 -> min 0)
    h_labels = snap.human.load_labels()
    assert len(h_labels) == 1
    assert (h_labels[0].gene_id, h_labels[0].class_id, h_labels[0].min_distance) == (
        "NCBIGene:1956",
        "MP:0005385",
        0,
    )
    assert h_labels[0].source_terms == ("HP:0001626", "HP:0001627")

    # Mouse IMPC viability + positive/tested_negative + MGI coexistence
    assert mouse_genes["NCBIGene:12578"].impc_viability == "viable"
    assert mouse_genes["NCBIGene:13649"].impc_viability == "lethal"
    assert mouse_genes["NCBIGene:22059"].impc_status == "phenotyped"  # via MPATH row
    assert mouse_genes["NCBIGene:22059"].impc_viability is None
    assert mouse_genes["NCBIGene:244890"].impc_status == "not_phenotyped"
    assert mouse_genes["NCBIGene:244890"].n_in_paralogs == 1

    m_labels = {(lbl.gene_id, lbl.class_id, lbl.source): lbl for lbl in snap.mouse.load_labels()}
    assert m_labels[("NCBIGene:12578", "MP:0003631", "IMPC")].status == "positive"
    assert m_labels[("NCBIGene:12578", "MP:0003631", "IMPC")].min_distance == 1
    assert m_labels[("NCBIGene:12578", "MP:0003631", "MGI")].status == "positive"
    assert m_labels[("NCBIGene:12578", "MP:0005385", "IMPC")].status == "tested_negative"
    assert m_labels[("NCBIGene:13649", "MP:0010768", "IMPC")].status == "positive"
    assert m_labels[("NCBIGene:13649", "MP:0005385", "IMPC")].status == "tested_negative"

    # Deterministic rebuild
    out2 = tmp_path / "snap2"
    build_snapshot(
        out2,
        repo_root=tmp_path,
        sources=sources,
        snapshot_id="synthetic-v1",
        created_at="2026-12-03T12:00:00Z",
        git_commit="abc1234",
    )
    m1 = json.loads((out1 / "manifest.json").read_text(encoding="utf-8"))
    m2 = json.loads((out2 / "manifest.json").read_text(encoding="utf-8"))
    assert m1 == m2


def test_kg_cli_missing_sources_returns_nonzero(tmp_path: Path) -> None:
    assert kg_cli(["build", "-o", str(tmp_path / "out"), "--repo-root", str(tmp_path)]) == 1
