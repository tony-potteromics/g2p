"""Contract v1 tests: schema, validator, loader, archiver, CLI, and repo boundaries."""

from __future__ import annotations

import ast
import io
import json
import shutil
import tarfile
from pathlib import Path

import pytest
import yaml

from g2p.contract import (
    BIAS_CONTROL_FEATURE_COLUMNS,
    BIOLOGICAL_FEATURE_COLUMNS,
    EDGE_LAYERS_V1,
    FORBIDDEN_GO_EVIDENCE_CODES,
    GENE_FEATURES_COLUMNS,
    SCHEMA_VERSION,
    SnapshotValidationError,
    build_manifest_files,
    load_snapshot,
    pack_snapshot,
    unpack_snapshot,
    validate_snapshot,
)
from g2p.contract.__main__ import main as contract_cli

REPO_ROOT = Path(__file__).resolve().parent.parent
TOY_SNAPSHOT = REPO_ROOT / "tests" / "fixtures" / "toy_snapshot"


def _copy_toy(tmp_path: Path) -> Path:
    dst = tmp_path / "toy_snapshot"
    shutil.copytree(TOY_SNAPSHOT, dst)
    return dst


def _refresh_manifest(snapshot_dir: Path) -> None:
    manifest_path = snapshot_dir / "manifest.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    manifest["files"] = {k: v.model_dump() for k, v in build_manifest_files(snapshot_dir).items()}
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")


def test_toy_snapshot_validates_and_loads() -> None:
    report = validate_snapshot(TOY_SNAPSHOT, raise_on_error=True)
    assert report.is_valid
    assert report.summary["schema_version"] == SCHEMA_VERSION
    assert report.summary["n_classes"] == 3
    assert report.summary["n_ortholog_pairs"] == 4

    snap = load_snapshot(TOY_SNAPSHOT, validate=True)
    assert snap.manifest.snapshot_id == "toy-v1"
    assert len(snap.load_classes()) == 3
    assert len(snap.load_orthologs()) == 4

    human_nodes = snap.human.load_nodes()
    cdkn2a = next(n for n in human_nodes if n.id == "NCBIGene:1029")
    assert "UniProtKB:P42771" in cdkn2a.xrefs
    assert "UniProtKB:Q8N726" in cdkn2a.xrefs

    for layer in EDGE_LAYERS_V1:
        assert len(snap.human.load_edges(layer)) >= 1  # type: ignore[arg-type]
        assert len(snap.mouse.load_edges(layer)) >= 1  # type: ignore[arg-type]

    assert len(snap.human.load_gene_features()) == 4
    assert len(snap.mouse.load_gene_features()) == 5
    assert len(snap.human.load_labels()) == 3
    assert len(snap.mouse.load_labels()) == 4


def test_gene_feature_column_partition() -> None:
    bio = set(BIOLOGICAL_FEATURE_COLUMNS)
    bias = set(BIAS_CONTROL_FEATURE_COLUMNS)
    assert bio & bias == set()
    assert ("gene_id",) + BIOLOGICAL_FEATURE_COLUMNS + BIAS_CONTROL_FEATURE_COLUMNS == (
        GENE_FEATURES_COLUMNS
    )


def test_deterministic_pack_and_unpack_roundtrip(tmp_path: Path) -> None:
    arch1 = tmp_path / "run1" / "toy-v1.tar.gz"
    arch2 = tmp_path / "run2" / "toy-v1.tar.gz"
    pack_snapshot(TOY_SNAPSHOT, arch1)
    pack_snapshot(TOY_SNAPSHOT, arch2)

    assert arch1.read_bytes() == arch2.read_bytes()
    assert Path(f"{arch1}.sha256").read_bytes() == Path(f"{arch2}.sha256").read_bytes()

    unpacked_dir = tmp_path / "unpacked"
    snap = unpack_snapshot(arch1, unpacked_dir)
    assert snap.manifest.snapshot_id == "toy-v1"
    assert len(snap.load_orthologs()) == 4

    # Corrupt sidecar sha256 -> must fail
    Path(f"{arch1}.sha256").write_text("0" * 64 + "  toy-v1.tar.gz\n", encoding="utf-8")
    with pytest.raises(ValueError, match="SHA-256 mismatch"):
        unpack_snapshot(arch1, tmp_path / "unpacked_bad")


def test_unpack_rejects_path_traversal(tmp_path: Path) -> None:
    bad_tar = tmp_path / "evil.tar.gz"
    with tarfile.open(bad_tar, "w:gz") as tf:
        info = tarfile.TarInfo(name="../escape.txt")
        payload = b"pwn"
        info.size = len(payload)
        tf.addfile(info, io.BytesIO(payload))

    with pytest.raises(ValueError, match="Unsafe path"):
        unpack_snapshot(bad_tar, tmp_path / "dest", verify_sha256=False)


def test_rejects_manifest_checksum_and_row_mismatch(tmp_path: Path) -> None:
    snap_dir = _copy_toy(tmp_path)
    classes_path = snap_dir / "cross_species" / "classes.tsv"
    classes_path.write_text(
        classes_path.read_text(encoding="utf-8")
        + "MP:0005378\tgrowth/size/body region phenotype\tHP:0001507\tfalse\n",
        encoding="utf-8",
    )
    with pytest.raises(SnapshotValidationError, match="sha256 mismatch"):
        validate_snapshot(snap_dir, raise_on_error=True)


@pytest.mark.parametrize("bad_code", sorted(FORBIDDEN_GO_EVIDENCE_CODES))
def test_rejects_forbidden_go_evidence_codes(tmp_path: Path, bad_code: str) -> None:
    snap_dir = _copy_toy(tmp_path)
    go_edge_path = snap_dir / "human" / "edges" / "gene_has_go_term.tsv"
    sorted_codes = "|".join(sorted(["IDA", bad_code]))
    text = go_edge_path.read_text(encoding="utf-8").replace("IDA|TAS", sorted_codes)
    go_edge_path.write_text(text, encoding="utf-8")
    _refresh_manifest(snap_dir)

    with pytest.raises(SnapshotValidationError, match="Forbidden GO evidence code"):
        validate_snapshot(snap_dir, raise_on_error=True)


def test_rejects_unsorted_or_doubled_curies(tmp_path: Path) -> None:
    snap_dir = _copy_toy(tmp_path)
    nodes_path = snap_dir / "human" / "nodes.tsv"
    # Unsorted pipe list
    text = nodes_path.read_text(encoding="utf-8").replace(
        "UniProtKB:P42771|UniProtKB:Q8N726",
        "UniProtKB:Q8N726|UniProtKB:P42771",
    )
    nodes_path.write_text(text, encoding="utf-8")
    _refresh_manifest(snap_dir)
    with pytest.raises(SnapshotValidationError, match="sorted lexicographically"):
        validate_snapshot(snap_dir, raise_on_error=True)

    # Doubled prefix HGNC:HGNC:
    snap_dir2 = _copy_toy(tmp_path / "case2")
    nodes_path2 = snap_dir2 / "human" / "nodes.tsv"
    nodes_path2.write_text(
        nodes_path2.read_text(encoding="utf-8").replace("HGNC:1787", "HGNC:HGNC:1787"),
        encoding="utf-8",
    )
    _refresh_manifest(snap_dir2)
    with pytest.raises(SnapshotValidationError, match="duplicated prefix"):
        validate_snapshot(snap_dir2, raise_on_error=True)


@pytest.mark.parametrize("sentinel", ["NA", "-"])
def test_rejects_forbidden_missing_sentinels(tmp_path: Path, sentinel: str) -> None:
    snap_dir = _copy_toy(tmp_path)
    feat_path = snap_dir / "mouse" / "gene_features.tsv"
    lines = feat_path.read_text(encoding="utf-8").splitlines()
    # Replace cds_length on NCBIGene:244890 (col 1 currently empty) with forbidden sentinel
    parts = lines[4].split("\t")
    parts[1] = sentinel
    lines[4] = "\t".join(parts)
    feat_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    _refresh_manifest(snap_dir)

    with pytest.raises(SnapshotValidationError, match="forbidden missing sentinel"):
        validate_snapshot(snap_dir, raise_on_error=True)


def test_rejects_ppi_self_loop_and_inverted_order(tmp_path: Path) -> None:
    snap_dir = _copy_toy(tmp_path)
    ppi_path = snap_dir / "human" / "edges" / "gene_interacts_with_gene.tsv"
    ppi_path.write_text(
        "source_id\ttarget_id\tn_low_throughput\tn_high_throughput\tn_publications\n"
        "NCBIGene:7157\tNCBIGene:1029\t3\t1\t4\n",
        encoding="utf-8",
    )
    _refresh_manifest(snap_dir)
    with pytest.raises(SnapshotValidationError, match="source_id < target_id"):
        validate_snapshot(snap_dir, raise_on_error=True)

    snap_dir2 = _copy_toy(tmp_path / "selfloop")
    ppi_path2 = snap_dir2 / "human" / "edges" / "gene_interacts_with_gene.tsv"
    ppi_path2.write_text(
        "source_id\ttarget_id\tn_low_throughput\tn_high_throughput\tn_publications\n"
        "NCBIGene:1029\tNCBIGene:1029\t1\t0\t1\n",
        encoding="utf-8",
    )
    _refresh_manifest(snap_dir2)
    with pytest.raises(SnapshotValidationError, match="Self-loop"):
        validate_snapshot(snap_dir2, raise_on_error=True)


def test_rejects_cross_species_pathway_and_broken_edge_ref(tmp_path: Path) -> None:
    snap_dir = _copy_toy(tmp_path)
    nodes_path = snap_dir / "human" / "nodes.tsv"
    nodes_path.write_text(
        nodes_path.read_text(encoding="utf-8").replace("R-HSA-69278", "R-MMU-69278"),
        encoding="utf-8",
    )
    pw_path = snap_dir / "human" / "edges" / "gene_in_pathway.tsv"
    pw_path.write_text(
        pw_path.read_text(encoding="utf-8").replace("R-HSA-69278", "R-MMU-69278"),
        encoding="utf-8",
    )
    _refresh_manifest(snap_dir)
    with pytest.raises(SnapshotValidationError, match="invalid for species 'human'"):
        validate_snapshot(snap_dir, raise_on_error=True)

    snap_dir2 = _copy_toy(tmp_path / "dangling")
    expr_path = snap_dir2 / "human" / "edges" / "gene_expressed_in_tissue.tsv"
    expr_path.write_text(
        expr_path.read_text(encoding="utf-8").replace("UBERON:0000955", "UBERON:9999999"),
        encoding="utf-8",
    )
    _refresh_manifest(snap_dir2)
    with pytest.raises(SnapshotValidationError, match="not in human/nodes.tsv"):
        validate_snapshot(snap_dir2, raise_on_error=True)


def test_rejects_orthology_type_mismatch(tmp_path: Path) -> None:
    snap_dir = _copy_toy(tmp_path)
    orth_path = snap_dir / "cross_species" / "orthologs.tsv"
    orth_path.write_text(
        orth_path.read_text(encoding="utf-8").replace("1:many", "1:1"),
        encoding="utf-8",
    )
    _refresh_manifest(snap_dir)
    with pytest.raises(SnapshotValidationError, match="conflicts with bipartite degrees"):
        validate_snapshot(snap_dir, raise_on_error=True)


def test_rejects_label_species_and_status_leakage(tmp_path: Path) -> None:
    snap_dir = _copy_toy(tmp_path)
    human_labels = snap_dir / "human" / "labels.tsv"
    human_labels.write_text(
        "gene_id\tclass_id\tstatus\tsource\tsource_terms\tmin_distance\n"
        "NCBIGene:1029\tMP:0003631\ttested_negative\tIMPC\t\t\n",
        encoding="utf-8",
    )
    _refresh_manifest(snap_dir)
    with pytest.raises(SnapshotValidationError, match="human labels allow only"):
        validate_snapshot(snap_dir, raise_on_error=True)

    snap_dir2 = _copy_toy(tmp_path / "bad_neg")
    mouse_labels = snap_dir2 / "mouse" / "labels.tsv"
    lines = mouse_labels.read_text(encoding="utf-8").splitlines()
    parts = lines[1].split("\t")
    parts[4] = "MP:0003631"
    lines[1] = "\t".join(parts)
    mouse_labels.write_text("\n".join(lines) + "\n", encoding="utf-8")
    _refresh_manifest(snap_dir2)
    with pytest.raises(SnapshotValidationError, match="tested_negative label must have empty"):
        validate_snapshot(snap_dir2, raise_on_error=True)


def test_rejects_feature_species_leakage_and_missing_gene(tmp_path: Path) -> None:
    snap_dir = _copy_toy(tmp_path)
    mouse_feat = snap_dir / "mouse" / "gene_features.tsv"
    lines = mouse_feat.read_text(encoding="utf-8").splitlines()
    parts = lines[1].split("\t")
    parts[7] = "0.95"  # gnomad_pli on mouse
    lines[1] = "\t".join(parts)
    mouse_feat.write_text("\n".join(lines) + "\n", encoding="utf-8")
    _refresh_manifest(snap_dir)
    with pytest.raises(SnapshotValidationError, match="mouse row must leave gnomAD fields empty"):
        validate_snapshot(snap_dir, raise_on_error=True)

    snap_dir2 = _copy_toy(tmp_path / "missing_gene")
    human_feat = snap_dir2 / "human" / "gene_features.tsv"
    human_lines = human_feat.read_text(encoding="utf-8").splitlines()[:-1]
    human_feat.write_text("\n".join(human_lines) + "\n", encoding="utf-8")
    _refresh_manifest(snap_dir2)
    with pytest.raises(SnapshotValidationError, match="missing feature rows"):
        validate_snapshot(snap_dir2, raise_on_error=True)


def test_cli_validate_command(tmp_path: Path) -> None:
    assert contract_cli(["validate", str(TOY_SNAPSHOT)]) == 0
    broken = _copy_toy(tmp_path)
    (broken / "manifest.json").unlink()
    assert contract_cli(["validate", str(broken)]) == 1


def test_sources_yaml_registry() -> None:
    sources_path = REPO_ROOT / "resources" / "sources.yaml"
    data = yaml.safe_load(sources_path.read_text(encoding="utf-8"))
    assert data["schema_version"] == "1.0"
    assert len(data["sources"]) >= 10

    raw_dir_present = (REPO_ROOT / "data" / "raw").is_dir()
    for src in data["sources"]:
        for entry in src["files"]:
            rel = entry["path"]
            full = REPO_ROOT / rel
            if rel.startswith("data/raw/") and not raw_dir_present:
                continue
            assert full.is_file(), f"Declared source file missing on disk: {rel}"


def test_module_import_boundaries() -> None:
    src_root = REPO_ROOT / "src" / "g2p"
    forbidden_by_pkg: dict[str, set[str]] = {
        "contract": {"g2p.kg", "g2p.analysis", "g2p.ml"},
        "analysis": {"g2p.kg"},
        "ml": {"g2p.kg"},
    }
    for pkg, forbidden in forbidden_by_pkg.items():
        for py_file in (src_root / pkg).rglob("*.py"):
            tree = ast.parse(py_file.read_text(encoding="utf-8"), filename=str(py_file))
            for node in ast.walk(tree):
                if isinstance(node, ast.Import):
                    for alias in node.names:
                        for bad in forbidden:
                            assert alias.name != bad and not alias.name.startswith(f"{bad}."), (
                                f"{py_file} imports forbidden module {alias.name}"
                            )
                elif isinstance(node, ast.ImportFrom) and node.module:
                    for bad in forbidden:
                        assert node.module != bad and not node.module.startswith(f"{bad}."), (
                            f"{py_file} imports from forbidden module {node.module}"
                        )
