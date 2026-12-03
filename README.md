# Disentangling molecular predictors of genotype-to-phenotype relationships

Implementation repository for analyzing and predicting genotype-to-phenotype relationships in human and mouse.
1. Intra-species and cross-species ML models with molecular layer ablation studies (`human/`, `mouse/`).
2. Direct human–mouse ortholog concordance vs. divergence analysis with explicit ascertainment bias controls.

## Package Architecture (`g2p`)

The repository is structured as a single `uv` package (`g2p`) with strict internal module boundaries:
- `g2p.contract` — v1 snapshot schema ([SPEC.md](SPEC.md)), validator, typed loader, and deterministic release archiver (`.tar.gz` + `.sha256`).
- `g2p.kg` — raw data source parsers (`data/raw/`) and snapshot builder.
- `g2p.analysis`, `g2p.ml` — consume validated snapshots exclusively through `g2p.contract` and must not import `g2p.kg`.

See [SPEC.md](SPEC.md) for the snapshot format and anti-leakage specification, and [resources/sources.yaml](resources/sources.yaml) for the raw source registry and versions.

## Quickstart

```bash
uv sync
uv run pytest
uv run python -m g2p.contract validate tests/fixtures/toy_snapshot
uv run python -m g2p.kg build -o data/snapshots/v1.0.0 --snapshot-id g2p-v1.0.0
```
