"""Comprehensive snapshot contract validator."""

from __future__ import annotations

import json
from collections import defaultdict
from collections.abc import Callable, Iterable
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from pydantic import ValidationError

from g2p.contract.archive import EXPECTED_TSV_RELPATHS, compute_sha256, count_tsv_rows
from g2p.contract.schema import (
    CLASSES_COLUMNS,
    EDGE_COLUMNS,
    EDGE_ENDPOINT_TYPES,
    EDGE_LAYERS_V1,
    EDGE_ROW_MODELS,
    GENE_FEATURES_COLUMNS,
    LABELS_COLUMNS,
    NODES_COLUMNS,
    ORTHOLOGS_COLUMNS,
    REACTOME_HUMAN_RE,
    REACTOME_MOUSE_RE,
    SPECIES,
    GeneFeatureRow,
    LabelRow,
    Manifest,
    NodeRow,
    OrthologRow,
    PhenotypeClassRow,
)


class SnapshotValidationError(ValueError):
    """Raised when a snapshot violates one or more contract v1 invariants."""

    def __init__(self, errors: list[str]) -> None:
        self.errors = list(errors)
        preview = "\n".join(f"  - {err}" for err in self.errors[:20])
        extra = f"\n  ... and {len(self.errors) - 20} more" if len(self.errors) > 20 else ""
        super().__init__(
            f"Snapshot validation failed with {len(self.errors)} error(s):\n{preview}{extra}"
        )


@dataclass(frozen=True)
class ValidationReport:
    """Result of validating a snapshot directory."""

    errors: list[str]
    summary: dict[str, Any] = field(default_factory=dict)

    @property
    def is_valid(self) -> bool:
        """Return ``True`` when no validation errors were found."""
        return len(self.errors) == 0

    def raise_for_errors(self) -> None:
        """Raise ``SnapshotValidationError`` if ``errors`` is non-empty."""
        if self.errors:
            raise SnapshotValidationError(self.errors)


def _iter_tsv_rows(
    path: Path,
    rel_path: str,
    expected_columns: tuple[str, ...],
    errors: list[str],
) -> Iterable[tuple[int, dict[str, str]]]:
    """Stream raw TSV row dicts while checking UTF-8, LF endings, and exact column headers."""
    try:
        raw_text = path.read_text(encoding="utf-8")
    except UnicodeDecodeError as exc:
        errors.append(f"{rel_path}: invalid UTF-8 encoding ({exc})")
        return

    if "\r" in raw_text:
        errors.append(f"{rel_path}: contains CR ('\\r') line endings; expected LF ('\\n')")

    lines = raw_text.splitlines()
    if not lines:
        errors.append(f"{rel_path}: missing header row")
        return

    header = lines[0].split("\t")
    if tuple(header) != expected_columns:
        errors.append(
            f"{rel_path}:1: invalid columns {header!r}; expected {list(expected_columns)!r}"
        )
        return

    n_cols = len(expected_columns)
    for line_no, line in enumerate(lines[1:], start=2):
        parts = line.split("\t")
        if len(parts) != n_cols:
            errors.append(
                f"{rel_path}:{line_no}: expected {n_cols} tab-separated columns, got {len(parts)}"
            )
            continue
        yield line_no, dict(zip(expected_columns, parts, strict=True))


def _parse_table[T](
    snapshot_dir: Path,
    rel_path: str,
    expected_columns: tuple[str, ...],
    parser: Callable[[dict[str, str]], T],
    pk_fn: Callable[[T], Any],
    errors: list[str],
) -> list[T]:
    """Parse all rows of a TSV table, checking row models, PK uniqueness, and PK sort order."""
    path = snapshot_dir / rel_path
    rows: list[T] = []
    seen_pks: set[Any] = set()
    prev_pk: Any = None
    sort_error_reported = False

    for line_no, raw_row in _iter_tsv_rows(path, rel_path, expected_columns, errors):
        try:
            model = parser(raw_row)
        except (ValidationError, ValueError) as exc:
            errors.append(f"{rel_path}:{line_no}: {exc}")
            continue

        pk = pk_fn(model)
        if pk in seen_pks:
            errors.append(f"{rel_path}:{line_no}: duplicate primary key {pk!r}")
        else:
            seen_pks.add(pk)

        if prev_pk is not None and pk < prev_pk and not sort_error_reported:
            errors.append(
                f"{rel_path}:{line_no}: rows are not sorted by primary key ({pk!r} < {prev_pk!r})"
            )
            sort_error_reported = True
        prev_pk = pk
        rows.append(model)
    return rows


def _expected_orthology_type(deg_human: int, deg_mouse: int) -> str:
    if deg_human == 1 and deg_mouse == 1:
        return "1:1"
    if deg_human > 1 and deg_mouse == 1:
        return "1:many"
    if deg_human == 1 and deg_mouse > 1:
        return "many:1"
    return "many:many"


def validate_snapshot(
    snapshot_dir: Path | str,
    *,
    raise_on_error: bool = True,
) -> ValidationReport:
    """Validate a snapshot directory against Snapshot Contract v1."""
    root = Path(snapshot_dir)
    errors: list[str] = []
    summary: dict[str, Any] = {}

    if not root.is_dir():
        errors.append(f"Snapshot directory does not exist: {root}")
        report = ValidationReport(errors=errors, summary=summary)
        if raise_on_error:
            report.raise_for_errors()
        return report

    manifest_path = root / "manifest.json"
    if not manifest_path.is_file():
        errors.append("Missing manifest.json at snapshot root")
        report = ValidationReport(errors=errors, summary=summary)
        if raise_on_error:
            report.raise_for_errors()
        return report

    try:
        manifest_raw = json.loads(manifest_path.read_text(encoding="utf-8"))
        manifest = Manifest.model_validate(manifest_raw)
    except (json.JSONDecodeError, ValidationError, ValueError) as exc:
        errors.append(f"manifest.json: {exc}")
        report = ValidationReport(errors=errors, summary=summary)
        if raise_on_error:
            report.raise_for_errors()
        return report

    summary["snapshot_id"] = manifest.snapshot_id
    summary["schema_version"] = manifest.schema_version

    expected_set = set(EXPECTED_TSV_RELPATHS)
    actual_set = set(manifest.files.keys())
    if actual_set != expected_set:
        missing_in_manifest = sorted(expected_set - actual_set)
        extra_in_manifest = sorted(actual_set - expected_set)
        if missing_in_manifest:
            errors.append(f"manifest.json: missing files entries: {missing_in_manifest}")
        if extra_in_manifest:
            errors.append(f"manifest.json: unexpected files entries: {extra_in_manifest}")

    for rel_path in EXPECTED_TSV_RELPATHS:
        file_path = root / rel_path
        if not file_path.is_file():
            errors.append(f"Missing required snapshot file: {rel_path}")
            continue
        meta = manifest.files.get(rel_path)
        if meta is None:
            continue
        actual_sha = compute_sha256(file_path)
        if actual_sha != meta.sha256:
            errors.append(
                f"{rel_path}: sha256 mismatch (manifest={meta.sha256}, actual={actual_sha})"
            )
        try:
            actual_rows = count_tsv_rows(file_path)
        except ValueError as exc:
            errors.append(f"{rel_path}: {exc}")
            continue
        if actual_rows != meta.rows:
            errors.append(
                f"{rel_path}: row count mismatch (manifest={meta.rows}, actual={actual_rows})"
            )

    if any(not (root / rel_path).is_file() for rel_path in EXPECTED_TSV_RELPATHS):
        report = ValidationReport(errors=errors, summary=summary)
        if raise_on_error:
            report.raise_for_errors()
        return report

    # 1. Cross-species classes
    class_rows = _parse_table(
        root,
        "cross_species/classes.tsv",
        CLASSES_COLUMNS,
        PhenotypeClassRow.from_tsv_row,
        lambda r: r.class_id,
        errors,
    )
    class_ids = {r.class_id for r in class_rows}
    summary["n_classes"] = len(class_rows)

    # 2. Per-species nodes & edges
    nodes_by_species: dict[str, dict[str, set[str]]] = {}
    for sp in SPECIES:
        node_rows = _parse_table(
            root,
            f"{sp}/nodes.tsv",
            NODES_COLUMNS,
            NodeRow.from_tsv_row,
            lambda r: r.id,
            errors,
        )
        typed_ids: dict[str, set[str]] = defaultdict(set)
        pathway_re = REACTOME_HUMAN_RE if sp == "human" else REACTOME_MOUSE_RE
        for idx, node in enumerate(node_rows, start=2):
            if node.type == "pathway" and not pathway_re.fullmatch(node.id):
                errors.append(
                    f"{sp}/nodes.tsv:{idx}: pathway node {node.id!r} invalid for species {sp!r}"
                )
            typed_ids[node.type].add(node.id)
        nodes_by_species[sp] = typed_ids
        summary[f"{sp}_genes"] = len(typed_ids["gene"])

        for layer in EDGE_LAYERS_V1:
            rel_edge = f"{sp}/edges/{layer}.tsv"
            row_model = EDGE_ROW_MODELS[layer]
            edge_rows = _parse_table(
                root,
                rel_edge,
                EDGE_COLUMNS[layer],
                row_model.from_tsv_row,  # type: ignore[attr-defined]
                lambda r: (r.source_id, r.target_id),
                errors,
            )
            src_type, dst_type = EDGE_ENDPOINT_TYPES[layer]
            src_pool = typed_ids[src_type]
            dst_pool = typed_ids[dst_type]
            for idx, edge in enumerate(edge_rows, start=2):
                if edge.source_id not in src_pool:
                    errors.append(
                        f"{rel_edge}:{idx}: source_id {edge.source_id!r} not in "
                        f"{sp}/nodes.tsv ({src_type})"
                    )
                if edge.target_id not in dst_pool:
                    errors.append(
                        f"{rel_edge}:{idx}: target_id {edge.target_id!r} not in "
                        f"{sp}/nodes.tsv ({dst_type})"
                    )
            summary[f"{sp}_edges_{layer}"] = len(edge_rows)

    # 3. Cross-species orthologs
    ortholog_rows = _parse_table(
        root,
        "cross_species/orthologs.tsv",
        ORTHOLOGS_COLUMNS,
        OrthologRow.from_tsv_row,
        lambda r: (r.human_gene_id, r.mouse_gene_id),
        errors,
    )
    human_genes = nodes_by_species["human"]["gene"]
    mouse_genes = nodes_by_species["mouse"]["gene"]
    human_partners: dict[str, set[str]] = defaultdict(set)
    mouse_partners: dict[str, set[str]] = defaultdict(set)
    orth_types_by_human: dict[str, set[str]] = defaultdict(set)
    orth_types_by_mouse: dict[str, set[str]] = defaultdict(set)

    for idx, orth in enumerate(ortholog_rows, start=2):
        if orth.human_gene_id not in human_genes:
            errors.append(
                f"cross_species/orthologs.tsv:{idx}: human_gene_id {orth.human_gene_id!r} "
                "not in human/nodes.tsv"
            )
        if orth.mouse_gene_id not in mouse_genes:
            errors.append(
                f"cross_species/orthologs.tsv:{idx}: mouse_gene_id {orth.mouse_gene_id!r} "
                "not in mouse/nodes.tsv"
            )
        human_partners[orth.human_gene_id].add(orth.mouse_gene_id)
        mouse_partners[orth.mouse_gene_id].add(orth.human_gene_id)
        orth_types_by_human[orth.human_gene_id].add(orth.orthology_type)
        orth_types_by_mouse[orth.mouse_gene_id].add(orth.orthology_type)

    for idx, orth in enumerate(ortholog_rows, start=2):
        expected_type = _expected_orthology_type(
            len(human_partners[orth.human_gene_id]),
            len(mouse_partners[orth.mouse_gene_id]),
        )
        if orth.orthology_type != expected_type:
            errors.append(
                f"cross_species/orthologs.tsv:{idx}: orthology_type={orth.orthology_type!r} "
                f"conflicts with bipartite degrees ({expected_type!r})"
            )
    summary["n_ortholog_pairs"] = len(ortholog_rows)

    # 4. Per-species gene_features & labels
    for sp in SPECIES:
        rel_feat = f"{sp}/gene_features.tsv"
        feat_rows: list[GeneFeatureRow] = _parse_table(
            root,
            rel_feat,
            GENE_FEATURES_COLUMNS,
            GeneFeatureRow.from_tsv_row,
            lambda r: r.gene_id,
            errors,
        )
        sp_genes = nodes_by_species[sp]["gene"]
        feat_gene_ids = {r.gene_id for r in feat_rows}
        missing_feats = sorted(sp_genes - feat_gene_ids)
        extra_feats = sorted(feat_gene_ids - sp_genes)
        if missing_feats:
            errors.append(
                f"{rel_feat}: missing feature rows for {len(missing_feats)} gene(s), "
                f"e.g. {missing_feats[:5]}"
            )
        if extra_feats:
            errors.append(
                f"{rel_feat}: unknown gene_id(s) not in {sp}/nodes.tsv: {extra_feats[:5]}"
            )

        partners_map = human_partners if sp == "human" else mouse_partners
        types_map = orth_types_by_human if sp == "human" else orth_types_by_mouse

        for idx, feat in enumerate(feat_rows, start=2):
            partners = partners_map.get(feat.gene_id, set())
            expected_has_orth = bool(partners)
            if feat.has_ortholog != expected_has_orth:
                errors.append(
                    f"{rel_feat}:{idx}: has_ortholog={feat.has_ortholog} conflicts with "
                    f"orthologs.tsv ({expected_has_orth})"
                )
            if feat.n_orthologs != len(partners):
                errors.append(
                    f"{rel_feat}:{idx}: n_orthologs={feat.n_orthologs} != {len(partners)}"
                )
            if not partners:
                exp_orth_type = "none"
            else:
                pair_types = types_map[feat.gene_id]
                exp_orth_type = next(iter(pair_types)) if len(pair_types) == 1 else "many:many"
            if feat.orthology_type != exp_orth_type:
                errors.append(
                    f"{rel_feat}:{idx}: orthology_type={feat.orthology_type!r} != {exp_orth_type!r}"
                )

            if sp == "human":
                if any(
                    v is not None
                    for v in (
                        feat.impc_viability,
                        feat.impc_status,
                        feat.impc_n_procedures_successful,
                        feat.impc_n_top_mp_assayed,
                    )
                ):
                    errors.append(f"{rel_feat}:{idx}: human row must leave IMPC fields empty")
            else:
                if any(
                    v is not None
                    for v in (
                        feat.gnomad_pli,
                        feat.gnomad_loeuf,
                        feat.gnomad_lof_oe,
                        feat.gnomad_mis_oe,
                        feat.gnomad_mis_z,
                        feat.gnomad_syn_z,
                    )
                ):
                    errors.append(f"{rel_feat}:{idx}: mouse row must leave gnomAD fields empty")
                if feat.impc_status is None:
                    errors.append(f"{rel_feat}:{idx}: mouse row requires impc_status")
                if feat.impc_n_procedures_successful is None or feat.impc_n_top_mp_assayed is None:
                    errors.append(
                        f"{rel_feat}:{idx}: mouse row requires impc_n_procedures_successful "
                        "and impc_n_top_mp_assayed"
                    )
                if feat.impc_status == "not_phenotyped":
                    if (
                        feat.impc_n_procedures_successful != 0
                        or feat.impc_n_top_mp_assayed != 0
                        or feat.impc_viability is not None
                    ):
                        errors.append(
                            f"{rel_feat}:{idx}: not_phenotyped mouse gene must have 0 IMPC counts "
                            "and empty impc_viability"
                        )

        rel_lbl = f"{sp}/labels.tsv"
        label_rows: list[LabelRow] = _parse_table(
            root,
            rel_lbl,
            LABELS_COLUMNS,
            LabelRow.from_tsv_row,
            lambda r: (r.gene_id, r.class_id, r.source),
            errors,
        )
        for idx, lbl in enumerate(label_rows, start=2):
            if lbl.gene_id not in sp_genes:
                errors.append(f"{rel_lbl}:{idx}: gene_id {lbl.gene_id!r} not in {sp}/nodes.tsv")
            if lbl.class_id not in class_ids:
                errors.append(
                    f"{rel_lbl}:{idx}: class_id {lbl.class_id!r} not in cross_species/classes.tsv"
                )
            if sp == "human":
                if lbl.source != "HPO" or lbl.status != "positive":
                    errors.append(
                        f"{rel_lbl}:{idx}: human labels allow only "
                        "source='HPO' and status='positive'"
                    )
            else:
                if lbl.source == "HPO":
                    errors.append(f"{rel_lbl}:{idx}: mouse labels cannot use source='HPO'")
                if lbl.source == "MGI" and lbl.status != "positive":
                    errors.append(f"{rel_lbl}:{idx}: MGI labels allow only status='positive'")
        summary[f"{sp}_labels"] = len(label_rows)

    report = ValidationReport(errors=errors, summary=summary)
    if raise_on_error:
        report.raise_for_errors()
    return report
