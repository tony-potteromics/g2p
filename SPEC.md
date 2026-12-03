# Snapshot Contract v1 (`schema_version = "1.0.0"`)

This document defines the reproducible data snapshot contract for **Disentangling molecular predictors of genotype-to-phenotype relationships** covering two species: `human` and `mouse`.

## 1. Module Boundaries in `g2p`

The project is organized as a single `uv` package (`g2p`) with strict internal import boundaries:

- `g2p.contract` — schema definitions, validator, typed loader, and deterministic archiver (must not import `kg`, `analysis`, or `ml`).
- `g2p.kg` — raw source parsers (`data/raw/`) and snapshot builder.
- `g2p.analysis` and `g2p.ml` — consume validated snapshots exclusively through `g2p.contract` and **must not import `g2p.kg`**.

## 2. Forward Compatibility for v2 (Gene-Centric to Protein / PTM)

v1 is gene-centric (`NCBIGene` protein-coding universe) with a symmetric `nodes/<type>.tsv` + `edges/<layer>.tsv` layout. To enable additive protein and PTM layers in v2 without breaking v1 pipelines:
- `nodes/gene.tsv` stores `UniProtKB:<acc>` identifiers in `xrefs` (including multi-protein genes such as `CDKN2A`).
- New entity types (`nodes/protein.tsv`, `nodes/ptm_site.tsv`) and relation layers (`edges/gene_encodes_protein.tsv`, `edges/protein_interacts_with_protein.tsv`, `edges/protein_has_ptm.tsv`) can be added symmetrically alongside `nodes/gene.tsv` and `gene_*` without modifying existing v1 tables.

## 3. Snapshot Directory Layout

```text
<snapshot_dir>/
├── manifest.json
├── cross_species/
│   ├── classes.tsv
│   └── orthologs.tsv
├── human/
│   ├── nodes/
│   │   ├── gene.tsv
│   │   ├── go_term.tsv
│   │   ├── pathway.tsv
│   │   └── tissue.tsv
│   ├── edges/
│   │   ├── gene_interacts_with_gene.tsv
│   │   ├── gene_has_go_term.tsv
│   │   ├── gene_in_pathway.tsv
│   │   └── gene_expressed_in_tissue.tsv
│   └── labels.tsv
└── mouse/
    ├── nodes/
    │   ├── gene.tsv
    │   ├── go_term.tsv
    │   ├── pathway.tsv
    │   └── tissue.tsv
    ├── edges/
    │   ├── gene_interacts_with_gene.tsv
    │   ├── gene_has_go_term.tsv
    │   ├── gene_in_pathway.tsv
    │   └── gene_expressed_in_tissue.tsv
    └── labels.tsv
```

For distribution via GitHub Releases, `g2p.contract` packs a validated snapshot into a deterministic `.tar.gz` (`mtime=0`, sorted entries) and a `<archive>.tar.gz.sha256` sidecar file.

## 4. TSV Serialization Conventions

- Encoding: UTF-8, `\t` field delimiter, `\n` line endings (CR prohibited), mandatory header row.
- Determinism: rows in every TSV must be sorted lexicographically by primary key.
- Missing scalar values: **empty string `""` only**. Sentinels such as `NA`, `N/A`, `-`, `None`, and `null` are forbidden.
- Multi-value cells: pipe-delimited (`|`), deduplicated, sorted lexicographically (`""` when empty).
- Boolean values in TSV: lowercase `"true"` / `"false"`.
- CURIE normalization: `<Prefix>:<LocalId>` without duplicated prefixes (e.g., `HGNC:5`, `MGI:87854`, never `HGNC:HGNC:5`).

## 5. File Schemas

### 5.1. `manifest.json`

Strict JSON object (`extra="forbid"`):
- `schema_version`: `"1.0.0"`
- `snapshot_id`: non-empty snapshot identifier
- `created_at`: ISO-8601 UTC timestamp
- `git_commit`: commit SHA or `"unknown"`
- `species`: `["human", "mouse"]`
- `taxon_ids`: `{"human": "NCBITaxon:9606", "mouse": "NCBITaxon:10090"}`
- `sources`: list of `{"id": str, "version": str}`
- `files`: mapping `{relative_path: {"sha256": "<64-hex>", "rows": <int >= 0>}}` covering all 20 snapshot TSV files (row counts exclude the header).

### 5.2. `cross_species/classes.tsv`

Shared vocabulary of 25 top-level Mammalian Phenotype (`MP`) classes mapped from HPO root terms via `resources/HP2MP.tsv`.

> **Important (`HP2MP.tsv`):** For `rdfs:subClassOf` rows in `resources/HP2MP.tsv`, the mapping direction is inverted relative to standard OWL convention: `subject_id` holds the broader `MP:...` class and `object_id` holds the more specific `HP:...` root term. ETL maps `HP (object_id) -> MP (subject_id)`.

| Column | Type / Format | Constraints |
|---|---|---|
| `class_id` | `^MP:\d{7}$` | PK, unique |
| `class_name` | `str` | non-empty |
| `hp_root_ids` | `\|`-list of `^HP:\d{7}$` | non-empty, sorted, deduplicated |
| `is_viability_class` | `"true"` \| `"false"` | `"true"` for `MP:0010768` (`mortality/aging`) |

### 5.3. `cross_species/orthologs.tsv`

Human–mouse ortholog pairs from Alliance (`Stringent`), mapped to `NCBIGene`.

| Column | Type / Format | Constraints |
|---|---|---|
| `human_gene_id` | `^NCBIGene:\d+$` | must exist in `human/nodes/gene.tsv` |
| `mouse_gene_id` | `^NCBIGene:\d+$` | must exist in `mouse/nodes/gene.tsv` |
| `orthology_type` | `1:1` \| `1:many` \| `many:1` \| `many:many` | `human:mouse` convention (`1:many` = 1 human gene to >=2 mouse genes each linked to 1 human gene; `many:1` = >=2 human genes to 1 mouse gene); must match bipartite degrees in `orthologs.tsv` |
| `algorithms_match` | `int` | `>= 1` and `<= out_of_algorithms` |
| `out_of_algorithms` | `int` | `>= 1` |
| `is_best_human_to_mouse` | `"true"` \| `"false"` | — |
| `is_best_mouse_to_human` | `"true"` \| `"false"` | — |
| `algorithms` | `\|`-list of non-empty names | non-empty, sorted, deduplicated |

Primary key: `(human_gene_id, mouse_gene_id)`.

### 5.4. `<species>/nodes/*.tsv` (Typed Node Tables)

All node IDs within a species must be globally unique across node tables, and every table is sorted lexicographically by `id` (PK).

#### 5.4.1. `<species>/nodes/gene.tsv`

Protein-coding gene universe with identity columns (`GENE_IDENTITY_COLUMNS`), biological predictors (`BIOLOGICAL_FEATURE_COLUMNS`), and study / ascertainment-bias controls (`BIAS_CONTROL_FEATURE_COLUMNS`):

| Group | Column | Format & Constraints |
|---|---|---|
| Identity | `id` | `^NCBIGene:\d+$`, PK |
| Identity | `name` | non-empty gene symbol |
| Identity | `xrefs` | `\|`-list of CURIEs or `""` (sorted, deduplicated; allowed prefixes: `Ensembl:...`, `HGNC:...`, `MGI:...`, `MIM:...`, `UniProtKB:...` matching `^UniProtKB:[A-Z0-9-]+$`) |
| Biological | `cds_length` | `int >= 1` or `""` |
| Biological | `num_coding_exons` | `int >= 1` or `""` |
| Biological | `has_ortholog` | `"true"` \| `"false"` (must match `orthologs.tsv`) |
| Biological | `orthology_type` | `1:1` \| `1:many` \| `many:1` \| `many:many` \| `none` |
| Biological | `n_orthologs` | `int >= 0` (`0` iff `has_ortholog == "false"`) |
| Biological | `n_in_paralogs` | `int >= 0` (`0` iff `has_ortholog == "false"`) |
| Biological | `gnomad_pli` | `float [0, 1]` or `""` (`""` for `mouse`) |
| Biological | `gnomad_loeuf` | `float >= 0` or `""` (`""` for `mouse`) |
| Biological | `gnomad_lof_oe` | `float >= 0` or `""` (`""` for `mouse`) |
| Biological | `gnomad_mis_oe` | `float >= 0` or `""` (`""` for `mouse`) |
| Biological | `gnomad_mis_z` | `float` or `""` (`""` for `mouse`) |
| Biological | `gnomad_syn_z` | `float` or `""` (`""` for `mouse`) |
| Biological | `impc_viability` | `viable` \| `subviable` \| `lethal` \| `""` (`""` for `human`) |
| Bias control | `n_pubmed` | `int >= 0` (non-empty, from `gene2pubmed`) |
| Bias control | `impc_status` | `phenotyped` \| `not_phenotyped` for `mouse`; `""` for `human` |
| Bias control | `impc_n_procedures_successful` | `int >= 0` for `mouse`; `""` for `human` |
| Bias control | `impc_n_top_mp_assayed` | `int >= 0` for `mouse`; `""` for `human` |

#### 5.4.2. `<species>/nodes/go_term.tsv`

| Column | Type / Format | Constraints |
|---|---|---|
| `id` | `^GO:\d{7}$` | PK, unique |
| `name` | `str` | non-empty |
| `aspect` | `BP` \| `MF` \| `CC` | GO namespace |

#### 5.4.3. `<species>/nodes/pathway.tsv`

| Column | Type / Format | Constraints |
|---|---|---|
| `id` | `^Reactome:R-HSA-\d+$` (`human`) or `^Reactome:R-MMU-\d+$` (`mouse`) | PK, unique |
| `name` | `str` | non-empty |

#### 5.4.4. `<species>/nodes/tissue.tsv`

| Column | Type / Format | Constraints |
|---|---|---|
| `id` | `^UBERON:\d{7}$` | PK, unique |
| `name` | `str` | non-empty |

### 5.5. `<species>/edges/*.tsv` (Molecular Context Layers)

All `source_id` and `target_id` values must reference IDs in the corresponding `<species>/nodes/<type>.tsv` tables.

1. **`gene_interacts_with_gene.tsv`** (`gene` – `gene`, intraspecies physical interactions from BioGRID):
   - Columns: `source_id`, `target_id`, `n_low_throughput` (`int >= 0`), `n_high_throughput` (`int >= 0`), `n_publications` (`int >= 1`).
   - Invariants: canonical undirected representation `source_id < target_id` (no self-loops or duplicate undirected edges), `n_low_throughput + n_high_throughput >= 1`.

2. **`gene_has_go_term.tsv`** (`gene` -> `go_term`, NCBI `gene2go`):
   - Columns: `source_id`, `target_id`, `evidence_codes` (`|`-list), `n_publications` (`int >= 0`). (`aspect` is normalized onto `nodes/go_term.tsv`.)
   - Primary key: `(source_id, target_id)`.
   - **Anti-leakage rule:** exclude any annotation whose `Qualifier` contains `NOT` (e.g., `NOT enables`, `NOT involved_in`, `NOT located_in`) and **forbid** evidence codes `IEA`, `ND`, `IMP`, `IGI`, `HMP`, and `HGI`.

3. **`gene_in_pathway.tsv`** (`gene` -> `pathway`, Reactome):
   - Columns: `source_id`, `target_id`, `evidence_codes` (`|`-list, e.g. `TAS`, `IEA`).
   - Primary key: `(source_id, target_id)`.

4. **`gene_expressed_in_tissue.tsv`** (`gene` -> `tissue`, Bgee `Expression == "present"` on standalone `UBERON` terms):
   - Columns: `source_id`, `target_id`, `best_call_quality` (`gold quality` | `silver quality`), `max_expression_score` (`float` in `[0.0, 100.0]`), `min_fdr` (`float` in `[0.0, 1.0]`).
   - Primary key: `(source_id, target_id)`.

### 5.6. `<species>/labels.tsv`

Phenotype labels are strictly isolated from `edges/`.

| Column | Type / Format | Constraints |
|---|---|---|
| `gene_id` | `^NCBIGene:\d+$` | must exist in `<species>/nodes/gene.tsv` |
| `class_id` | `^MP:\d{7}$` | must exist in `cross_species/classes.tsv` |
| `status` | `positive` \| `tested_negative` | — |
| `source` | `HPO` \| `IMPC` \| `MGI` | — |
| `source_terms` | `\|`-list of `HP:\d{7}` or `MP:\d{7}` | non-empty iff `positive`; strictly `""` iff `tested_negative` |
| `min_distance` | `int >= 0` or `""` | non-empty iff `positive`; strictly `""` iff `tested_negative` |

Primary key: `(gene_id, class_id, source)`.

Species-specific rules:
- `human`: only `source == "HPO"` and `status == "positive"` (`source_terms` contains `HP:\d{7}`).
- `mouse`: `source == "IMPC"` (`positive` and `tested_negative`) and `source == "MGI"` (`positive` only); `source_terms` for `positive` contains `MP:\d{7}`.
