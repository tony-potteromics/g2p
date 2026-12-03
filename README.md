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

### 1. Environment & Tests

```bash
uv sync
uv run pytest
uv run python -m g2p.contract validate tests/fixtures/toy_snapshot
```

### 2. Download & Validate a Published Snapshot

Pulling a release archive. `unpack` automatically verifies the `.sha256` sidecar and runs full Contract v1 validation:

```bash
gh release download snapshot-v1.0.0-rc1 -R tony-potteromics/g2p \
  --dir data/releases --clobber

uv run python -m g2p.contract unpack \
  data/releases/g2p-snapshot-v1.0.0.tar.gz \
  -d data/snapshots

# Optional standalone re-validation
uv run python -m g2p.contract validate data/snapshots/v1.0.0
```

### 3. Build, Pack & Upload a Snapshot Release

```bash
uv run python -m g2p.kg build -o data/snapshots/v1.0.0 --snapshot-id g2p-v1.0.0

uv run python -m g2p.contract pack data/snapshots/v1.0.0 \
  -o data/releases/g2p-snapshot-v1.0.0.tar.gz

gh release create <tag> \
  data/releases/g2p-snapshot-v1.0.0.tar.gz \
  data/releases/g2p-snapshot-v1.0.0.tar.gz.sha256 \
  --target dev \
  --title "Snapshot <version>"
```
