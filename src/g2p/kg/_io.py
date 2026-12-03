"""Streaming I/O and deterministic TSV writing helpers for ``g2p.kg``."""

from __future__ import annotations

import gzip
import io
import shutil
import subprocess
from collections.abc import Iterable, Iterator, Sequence
from contextlib import contextmanager
from pathlib import Path

_LARGE_GZ_BYTES = 1_000_000


@contextmanager
def open_text_stream(path: Path) -> Iterator[io.TextIOBase]:
    """Stream text lines from plain or ``.gz`` files, using ``gzip -dc`` for large archives."""
    if path.suffix != ".gz":
        with path.open("r", encoding="utf-8", errors="replace", newline="") as fh:
            yield fh
        return

    gzip_bin = shutil.which("gzip")
    if gzip_bin and path.stat().st_size >= _LARGE_GZ_BYTES:
        proc = subprocess.Popen(
            [gzip_bin, "-dc", str(path)],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
        )
        assert proc.stdout is not None
        wrapper = io.TextIOWrapper(proc.stdout, encoding="utf-8", errors="replace", newline="")
        early_close = False
        try:
            yield wrapper
        except BaseException:
            early_close = True
            raise
        finally:
            try:
                wrapper.close()
            except BrokenPipeError:
                pass
            stderr_bytes = proc.stderr.read() if proc.stderr is not None else b""
            if proc.stderr is not None:
                proc.stderr.close()
            if proc.poll() is None:
                proc.terminate()
            ret = proc.wait()
            if not early_close and ret != 0:
                msg = stderr_bytes.decode("utf-8", errors="replace").strip()
                raise RuntimeError(f"gzip -dc failed on {path} (exit {ret}): {msg}")
        return

    with gzip.open(path, "rt", encoding="utf-8", errors="replace", newline="") as fh:
        yield fh


def write_tsv(
    path: Path,
    columns: tuple[str, ...],
    rows: Iterable[Sequence[str]],
) -> None:
    """Write a UTF-8 TSV with LF endings and strict column count assertion."""
    path.parent.mkdir(parents=True, exist_ok=True)
    n_cols = len(columns)
    with path.open("w", encoding="utf-8", newline="\n") as fh:
        fh.write("\t".join(columns))
        fh.write("\n")
        for row in rows:
            if len(row) != n_cols:
                raise ValueError(f"{path}: expected {n_cols} columns, got {len(row)}: {row!r}")
            fh.write("\t".join(row))
            fh.write("\n")


def fmt_bool(value: bool) -> str:
    """Format a boolean as lowercase ``'true'`` or ``'false'``."""
    return "true" if value else "false"


def fmt_opt_int(value: int | None) -> str:
    """Format an optional integer using empty string ``''`` for ``None``."""
    return "" if value is None else str(value)


def fmt_opt_float(value: float | None) -> str:
    """Format an optional float using empty string ``''`` for ``None``."""
    return "" if value is None else f"{value:.6g}"


def fmt_pipe(values: Iterable[str]) -> str:
    """Format an iterable of strings as a sorted, deduplicated pipe-delimited string."""
    cleaned = sorted({v for v in values if v})
    return "|".join(cleaned)
