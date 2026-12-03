"""Deterministic snapshot archiving, checksums, and safe extraction."""

from __future__ import annotations

import gzip
import hashlib
import os
import tarfile
from pathlib import Path
from typing import TYPE_CHECKING

from g2p.contract.schema import EDGE_LAYERS_V1, SPECIES, FileChecksum

if TYPE_CHECKING:
    from g2p.contract.loader import Snapshot

EXPECTED_TSV_RELPATHS: tuple[str, ...] = tuple(
    sorted(
        [
            "cross_species/classes.tsv",
            "cross_species/orthologs.tsv",
            *[f"{sp}/nodes.tsv" for sp in SPECIES],
            *[f"{sp}/gene_features.tsv" for sp in SPECIES],
            *[f"{sp}/labels.tsv" for sp in SPECIES],
            *[f"{sp}/edges/{layer}.tsv" for sp in SPECIES for layer in EDGE_LAYERS_V1],
        ]
    )
)


def compute_sha256(path: Path) -> str:
    """Return lowercase hexadecimal SHA-256 digest for ``path``."""
    digest = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def count_tsv_rows(path: Path) -> int:
    """Count data rows in a TSV file (excluding the header line)."""
    with path.open("r", encoding="utf-8", newline="") as fh:
        header = fh.readline()
        if not header:
            raise ValueError(f"Empty TSV file (missing header): {path}")
        return sum(1 for _ in fh)


def build_manifest_files(snapshot_dir: Path) -> dict[str, FileChecksum]:
    """Compute ``FileChecksum`` entries for all expected TSV files in ``snapshot_dir``."""
    snapshot_dir = Path(snapshot_dir)
    result: dict[str, FileChecksum] = {}
    for rel_path in EXPECTED_TSV_RELPATHS:
        full_path = snapshot_dir / rel_path
        if not full_path.is_file():
            raise FileNotFoundError(f"Missing expected snapshot file: {full_path}")
        result[rel_path] = FileChecksum(
            sha256=compute_sha256(full_path),
            rows=count_tsv_rows(full_path),
        )
    return result


def pack_snapshot(snapshot_dir: Path | str, archive_path: Path | str) -> Path:
    """Validate and pack ``snapshot_dir`` into a deterministic ``.tar.gz`` + ``.sha256``."""
    from g2p.contract.validator import validate_snapshot

    src_dir = Path(snapshot_dir).resolve()
    validate_snapshot(src_dir, raise_on_error=True)

    out_path = Path(archive_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    root_name = src_dir.name
    rel_files = ("manifest.json", *EXPECTED_TSV_RELPATHS)

    with out_path.open("wb") as raw_out:
        with gzip.GzipFile(filename="", fileobj=raw_out, mode="wb", mtime=0) as gz_out:
            with tarfile.open(fileobj=gz_out, mode="w") as tf:
                for rel_path in rel_files:
                    file_path = src_dir / rel_path
                    arcname = f"{root_name}/{rel_path}"
                    info = tf.gettarinfo(str(file_path), arcname=arcname)
                    info.mtime = 0
                    info.uid = 0
                    info.gid = 0
                    info.uname = ""
                    info.gname = ""
                    info.mode = 0o644
                    with file_path.open("rb") as src_fh:
                        tf.addfile(info, src_fh)

    sidecar = Path(f"{out_path}.sha256")
    archive_sha = compute_sha256(out_path)
    sidecar.write_text(f"{archive_sha}  {out_path.name}\n", encoding="utf-8")
    return out_path


def _validate_tar_member(member: tarfile.TarInfo, dest_root: Path) -> Path:
    """Guard against path traversal, symlinks, and special files in tar archives."""
    if member.issym() or member.islnk():
        raise ValueError(f"Unsafe link entry in archive: {member.name}")
    if not (member.isreg() or member.isdir()):
        raise ValueError(f"Unsupported tar entry type for {member.name}")
    member_path = Path(member.name)
    if member_path.is_absolute() or ".." in member_path.parts:
        raise ValueError(f"Unsafe path in archive: {member.name}")
    resolved = (dest_root / member_path).resolve()
    dest_resolved = dest_root.resolve()
    if resolved != dest_resolved and dest_resolved not in resolved.parents:
        raise ValueError(f"Archive path escapes target directory: {member.name}")
    return resolved


def unpack_snapshot(
    archive_path: Path | str,
    target_dir: Path | str,
    *,
    verify_sha256: bool = True,
) -> Snapshot:
    """Safely extract, checksum-verify, validate, and load a packed snapshot archive."""
    from g2p.contract.loader import load_snapshot

    arch = Path(archive_path)
    if not arch.is_file():
        raise FileNotFoundError(f"Archive not found: {arch}")

    sidecar = Path(f"{arch}.sha256")
    if verify_sha256 and sidecar.is_file():
        expected_line = sidecar.read_text(encoding="utf-8").strip()
        expected_sha = expected_line.split()[0] if expected_line else ""
        actual_sha = compute_sha256(arch)
        if actual_sha != expected_sha:
            raise ValueError(
                f"Archive SHA-256 mismatch for {arch}: expected {expected_sha}, got {actual_sha}"
            )

    dest = Path(target_dir)
    dest.mkdir(parents=True, exist_ok=True)

    with tarfile.open(arch, mode="r:gz") as tf:
        members = tf.getmembers()
        for member in members:
            _validate_tar_member(member, dest)
        for member in members:
            out_path = _validate_tar_member(member, dest)
            if member.isdir():
                out_path.mkdir(parents=True, exist_ok=True)
            else:
                out_path.parent.mkdir(parents=True, exist_ok=True)
                extracted = tf.extractfile(member)
                if extracted is None:
                    raise ValueError(f"Cannot extract file member: {member.name}")
                with extracted, out_path.open("wb") as out_fh:
                    while True:
                        chunk = extracted.read(1024 * 1024)
                        if not chunk:
                            break
                        out_fh.write(chunk)
                os.chmod(out_path, 0o644)

    if (dest / "manifest.json").is_file():
        snapshot_root = dest
    else:
        candidates = [p for p in dest.iterdir() if p.is_dir() and (p / "manifest.json").is_file()]
        if len(candidates) != 1:
            raise ValueError(
                f"Expected exactly 1 snapshot directory with manifest.json under {dest}, "
                f"found {len(candidates)}"
            )
        snapshot_root = candidates[0]

    return load_snapshot(snapshot_root, validate=True)
