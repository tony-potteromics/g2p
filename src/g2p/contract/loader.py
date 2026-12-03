"""Typed snapshot loader for ``g2p.analysis`` and ``g2p.ml``."""

from __future__ import annotations

import csv
import json
from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path
from typing import Literal

from g2p.contract.schema import (
    EDGE_LAYERS_V1,
    EDGE_ROW_MODELS,
    NODE_ROW_MODELS,
    NODE_TYPES_V1,
    GeneExpressedRow,
    GeneHasGoRow,
    GeneInPathwayRow,
    GeneInteractsRow,
    GeneNodeRow,
    GoTermNodeRow,
    LabelRow,
    Manifest,
    NodeTypeLiteral,
    OrthologRow,
    PathwayNodeRow,
    PhenotypeClassRow,
    SpeciesLiteral,
    TissueNodeRow,
)
from g2p.contract.validator import validate_snapshot


def _read_tsv_models[T](path: Path, parser: Callable[[dict[str, str]], T]) -> list[T]:
    with path.open("r", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        return [parser(row) for row in reader]


@dataclass(frozen=True)
class SpeciesGraph:
    """Validated file handles and typed loaders for a single species directory."""

    species: SpeciesLiteral
    root: Path
    node_paths: dict[str, Path]
    edge_paths: dict[str, Path]
    labels_path: Path

    def load_nodes(
        self,
        node_type: NodeTypeLiteral,
    ) -> list[GeneNodeRow | GoTermNodeRow | PathwayNodeRow | TissueNodeRow]:
        """Load all typed node records from ``<species>/nodes/<node_type>.tsv``."""
        if node_type not in self.node_paths:
            raise KeyError(f"Unknown node type {node_type!r}; expected one of {NODE_TYPES_V1}")
        model_cls = NODE_ROW_MODELS[node_type]
        return _read_tsv_models(self.node_paths[node_type], model_cls.from_tsv_row)  # type: ignore[attr-defined]

    def load_genes(self) -> list[GeneNodeRow]:
        """Load all gene node records (identity + features) from ``<species>/nodes/gene.tsv``."""
        return _read_tsv_models(self.node_paths["gene"], GeneNodeRow.from_tsv_row)

    def load_labels(self) -> list[LabelRow]:
        """Load all phenotype label records from ``<species>/labels.tsv``."""
        return _read_tsv_models(self.labels_path, LabelRow.from_tsv_row)

    def load_edges(
        self,
        layer: Literal[
            "gene_interacts_with_gene",
            "gene_has_go_term",
            "gene_in_pathway",
            "gene_expressed_in_tissue",
        ],
    ) -> list[GeneInteractsRow | GeneHasGoRow | GeneInPathwayRow | GeneExpressedRow]:
        """Load all edge records for a given molecular layer."""
        if layer not in self.edge_paths:
            raise KeyError(f"Unknown edge layer {layer!r}; expected one of {EDGE_LAYERS_V1}")
        model_cls = EDGE_ROW_MODELS[layer]
        return _read_tsv_models(self.edge_paths[layer], model_cls.from_tsv_row)  # type: ignore[attr-defined]


@dataclass(frozen=True)
class Snapshot:
    """Validated handle to an on-disk snapshot directory."""

    root: Path
    manifest: Manifest
    classes_path: Path
    orthologs_path: Path
    human: SpeciesGraph
    mouse: SpeciesGraph

    def species_graph(self, species: SpeciesLiteral) -> SpeciesGraph:
        """Return the ``SpeciesGraph`` for ``'human'`` or ``'mouse'``."""
        if species == "human":
            return self.human
        if species == "mouse":
            return self.mouse
        raise ValueError(f"Unsupported species: {species!r}")

    def load_classes(self) -> list[PhenotypeClassRow]:
        """Load all cross-species phenotype classes from ``cross_species/classes.tsv``."""
        return _read_tsv_models(self.classes_path, PhenotypeClassRow.from_tsv_row)

    def load_orthologs(self) -> list[OrthologRow]:
        """Load all human-mouse ortholog pairs from ``cross_species/orthologs.tsv``."""
        return _read_tsv_models(self.orthologs_path, OrthologRow.from_tsv_row)


def _build_species_graph(root: Path, species: SpeciesLiteral) -> SpeciesGraph:
    sp_dir = root / species
    return SpeciesGraph(
        species=species,
        root=sp_dir,
        node_paths={ntype: sp_dir / "nodes" / f"{ntype}.tsv" for ntype in NODE_TYPES_V1},
        edge_paths={layer: sp_dir / "edges" / f"{layer}.tsv" for layer in EDGE_LAYERS_V1},
        labels_path=sp_dir / "labels.tsv",
    )


def load_snapshot(snapshot_dir: Path | str, *, validate: bool = True) -> Snapshot:
    """Load (and by default validate) a snapshot directory into a typed ``Snapshot``."""
    root = Path(snapshot_dir).resolve()
    if validate:
        validate_snapshot(root, raise_on_error=True)

    manifest_raw = json.loads((root / "manifest.json").read_text(encoding="utf-8"))
    manifest = Manifest.model_validate(manifest_raw)

    return Snapshot(
        root=root,
        manifest=manifest,
        classes_path=root / "cross_species" / "classes.tsv",
        orthologs_path=root / "cross_species" / "orthologs.tsv",
        human=_build_species_graph(root, "human"),
        mouse=_build_species_graph(root, "mouse"),
    )
