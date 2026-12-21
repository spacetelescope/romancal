"""
Parquet I/O for HEALPix skyval samples and skymatch offset tables.
"""

from __future__ import annotations

import json
import logging
import re
from collections.abc import Mapping, Sequence
from pathlib import Path

import numpy as np
from astropy.table import Table, vstack

log = logging.getLogger(__name__)

__all__ = [
    "ASN_OFFSET_KEY",
    "load_offset_table",
    "load_skyval_parquet",
    "lookup_offset",
    "normalize_exposure_key",
    "offset_path_from_asn",
    "write_offset_table",
    "write_skyval_parquet",
]

# Top-level ASN key for the offsets parquet path (one file per L3 ASN).
ASN_OFFSET_KEY = "skymatch_offset_file"

# Strip a single known product suffix + extension for offset-table keys.
_SUFFIX_RE = re.compile(
    r"(?i)(_segm|_cal|_skymatch|_cat|_i2d|_crf)?(\.asdf|\.parquet|\.h5|\.fits)?$"
)

_EXPOSURE_META_KEY = "exposure_meta"


def _duplicate_filenames(filenames: Sequence[str]) -> list[str]:
    """Return unique duplicate normalized exposure keys, preserving first-seen order."""
    seen: set[str] = set()
    dupes: list[str] = []
    for fname in filenames:
        if fname in seen:
            if fname not in dupes:
                dupes.append(fname)
        else:
            seen.add(fname)
    return dupes


def normalize_exposure_key(name: str | Path) -> str:
    """
    Normalize an exposure filename/stem for offset table lookup.

    Strips the final path component's extension and a single trailing Roman
    product suffix so ``..._cal.asdf``, ``..._segm.asdf``, and bare stems map
    to the same key.
    """
    stem = Path(str(name)).name
    stem = _SUFFIX_RE.sub("", stem)
    if "." in stem:
        stem = Path(stem).stem
    return stem


def write_skyval_parquet(
    outfile: str | Path,
    exposures: Sequence[Mapping],
) -> Path:
    """
    Write concatenated HEALPix skyval samples for one or more exposures.

    Table columns (per healpix cell row):

    * ``exposure_index`` : int — index into exposure metadata
    * ``healpix17`` : int
    * ``data`` : float32 — sky in DN/s
    * ``err`` : float32 — uncertainty in DN/s

    Per-exposure metadata is stored once in parquet table metadata under
    ``exposure_meta`` as JSON with arrays ``index``, ``filename``, and
    ``conversion_megajanskys`` (required, DN/s → MJy/sr). Optional per-exposure
    coarse coverage is stored under ``coverage`` as a JSON list of lists.

    Parameters
    ----------
    outfile
        Output path (written exactly as given).
    exposures
        Sequence of mappings, each with:

        * ``pixel``, ``value``, ``unc`` : arrays
        * ``filename`` : str
        * ``conversion_megajanskys`` : float (required)
        * ``coverage`` : optional 1-d array of coarse healpix indices
    """
    outfile = Path(outfile)
    outfile.parent.mkdir(parents=True, exist_ok=True)

    if not exposures:
        raise ValueError("exposures must be non-empty")

    tables = []
    exp_index: list[int] = []
    exp_filename: list[str] = []
    exp_conv: list[float] = []
    exp_coverage: list[list[int] | None] = []

    for i, exp in enumerate(exposures):
        pix = np.asarray(exp["pixel"], dtype=np.int64).reshape(-1)
        val = np.asarray(exp["value"], dtype=np.float32).reshape(-1)
        unc = np.asarray(exp["unc"], dtype=np.float32).reshape(-1)
        if pix.size != val.size or pix.size != unc.size:
            raise ValueError(
                f"exposure {i}: pixel/value/unc length mismatch "
                f"({pix.size}, {val.size}, {unc.size})"
            )
        if "conversion_megajanskys" not in exp:
            raise ValueError(f"exposure {i}: conversion_megajanskys is required")
        conv = float(exp["conversion_megajanskys"])
        if not np.isfinite(conv) or conv <= 0:
            raise ValueError(
                f"exposure {i}: conversion_megajanskys must be finite and > 0"
            )
        fname = normalize_exposure_key(exp["filename"])
        n = pix.size
        tables.append(
            Table(
                {
                    "exposure_index": np.full(n, i, dtype=np.int32),
                    "healpix17": pix,
                    "data": val,
                    "err": unc,
                }
            )
        )
        exp_index.append(i)
        exp_filename.append(fname)
        exp_conv.append(conv)
        if "coverage" in exp and exp["coverage"] is not None:
            exp_coverage.append(
                np.asarray(exp["coverage"], dtype=np.int64).reshape(-1).tolist()
            )
        else:
            exp_coverage.append(None)

    # Duplicate keys would make offset lookup / matching ambiguous.
    if dupes := _duplicate_filenames(exp_filename):
        raise ValueError(
            f"duplicate exposure filename(s) after normalization: {dupes!r}"
        )

    table = vstack(tables, join_type="exact")
    meta = {
        "index": exp_index,
        "filename": exp_filename,
        "conversion_megajanskys": exp_conv,
    }
    if any(c is not None for c in exp_coverage):
        meta["coverage"] = exp_coverage
    table.meta[_EXPOSURE_META_KEY] = json.dumps(meta)
    table.write(outfile, format="parquet", overwrite=True)
    log.info(
        "Wrote skyval parquet for %d exposure(s) (%d cells) to %s",
        len(exposures),
        len(table),
        outfile,
    )
    return outfile


def load_skyval_parquet(path: str | Path) -> list[dict[str, np.ndarray | float | str]]:
    """
    Load concatenated skyval parquet into one sample dict per exposure.

    Requires columns ``exposure_index``, ``healpix17``, ``data``, ``err`` and
    table metadata ``exposure_meta`` with ``filename`` and
    ``conversion_megajanskys`` per exposure.
    """
    path_str = str(path)
    table = Table.read(path_str, format="parquet")
    for col in ("exposure_index", "healpix17", "data", "err"):
        if col not in table.colnames:
            raise ValueError(f"{path_str} missing required column {col!r}")

    raw_meta = table.meta.get(_EXPOSURE_META_KEY)
    if not raw_meta:
        raise ValueError(
            f"{path_str} missing required table meta {_EXPOSURE_META_KEY!r}"
        )
    if isinstance(raw_meta, bytes | bytearray):
        raw_meta = raw_meta.decode("utf-8")
    meta = json.loads(raw_meta) if isinstance(raw_meta, str) else dict(raw_meta)

    for key in ("index", "filename", "conversion_megajanskys"):
        if key not in meta:
            raise ValueError(f"{path_str} exposure_meta missing {key!r}")

    indices = [int(x) for x in meta["index"]]
    filenames = [normalize_exposure_key(str(x)) for x in meta["filename"]]
    convs = [float(x) for x in meta["conversion_megajanskys"]]
    if not (len(indices) == len(filenames) == len(convs)):
        raise ValueError(f"{path_str} exposure_meta array lengths disagree")
    if any(c <= 0 or not np.isfinite(c) for c in convs):
        raise ValueError(f"{path_str} conversion_megajanskys must be finite and > 0")

    coverage_meta = meta.get("coverage")

    # Reject ambiguous exposure keys (same rule as write_skyval_parquet).
    if dupes := _duplicate_filenames(filenames):
        raise ValueError(
            f"{path_str} duplicate exposure filename(s) in exposure_meta: {dupes!r}"
        )

    # Sort once by exposure_index, then slice each exposure with searchsorted
    # so loading is O(n log n) rather than O(n_exp * n_rows).
    exp_idx = np.asarray(table["exposure_index"], dtype=np.int32)
    order = np.argsort(exp_idx, kind="mergesort")
    exp_idx_sorted = exp_idx[order]
    healpix_sorted = np.asarray(table["healpix17"], dtype=np.int64)[order]
    data_sorted = np.asarray(table["data"], dtype=np.float64)[order]
    err_sorted = np.asarray(table["err"], dtype=np.float64)[order]

    starts = np.searchsorted(exp_idx_sorted, indices, side="left")
    ends = np.searchsorted(exp_idx_sorted, indices, side="right")

    samples: list[dict[str, np.ndarray | float | str]] = []
    for i, fname, conv, start, end in zip(
        indices, filenames, convs, starts, ends, strict=True
    ):
        sample: dict[str, np.ndarray | float | str] = {
            "pixel": healpix_sorted[start:end].copy(),
            "value": data_sorted[start:end].copy(),
            "unc": err_sorted[start:end].copy(),
            "filename": fname,
            "conversion_megajanskys": conv,
        }
        if (
            coverage_meta is not None
            and i < len(coverage_meta)
            and coverage_meta[i] is not None
        ):
            sample["coverage"] = np.asarray(coverage_meta[i], dtype=np.int64)
        samples.append(sample)
    return samples


def write_offset_table(
    outfile: str | Path,
    filenames: Sequence[str],
    levels: Sequence[float],
) -> Path:
    """
    Write a skymatch offsets parquet table.

    Columns: ``filename``, ``level`` (values for ``meta.background.level``).
    ``outfile`` is written exactly as given.
    """
    outfile = Path(outfile)
    outfile.parent.mkdir(parents=True, exist_ok=True)

    keys = [normalize_exposure_key(f) for f in filenames]
    level_arr = np.asarray(levels, dtype=np.float64)
    if level_arr.shape[0] != len(keys):
        raise ValueError("filenames and levels must have the same length")

    table = Table({"filename": keys, "level": level_arr})
    table.write(outfile, format="parquet", overwrite=True)
    log.info("Wrote skymatch levels for %d exposures to %s", len(keys), outfile)
    return outfile


def load_offset_table(path: str | Path) -> dict[str, float]:
    """
    Load offsets parquet into ``{normalized_filename: level}``.

    Requires columns ``filename`` and ``level``.
    """
    path_str = str(path)
    table = Table.read(path_str, format="parquet")
    if "filename" not in table.colnames:
        raise ValueError(f"{path_str} missing filename column")
    if "level" not in table.colnames:
        raise ValueError(f"{path_str} missing level column")

    out: dict[str, float] = {}
    for name, level in zip(table["filename"], table["level"], strict=True):
        out[normalize_exposure_key(str(name))] = float(level)
    return out


def lookup_offset(filename: str | Path, table: Mapping[str, float]) -> float:
    """Look up pipeline level for an exposure name; raise if missing."""
    key = normalize_exposure_key(filename)
    if key not in table:
        raise KeyError(
            f"No skymatch offset for {filename!r} (key={key!r}); have {len(table)} entries"
        )
    return table[key]


def offset_path_from_asn(asn: Mapping) -> str | None:
    """
    Return the top-level ``skymatch_offset_file`` string from an ASN, if set.

    Path joining / URL handling is left to ``ModelLibrary._member_to_filename``
    (same rules as association science members).
    """
    raw = asn.get(ASN_OFFSET_KEY)
    if not raw:
        return None
    return str(raw)
