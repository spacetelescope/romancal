#!/usr/bin/env python
"""
Export L2 segmentation skyvals to a single concatenated parquet file.

Example
-------
$ roman_export_skyvals_parquet -o skyvals.parquet path/to/*_segm.asdf
"""

from __future__ import annotations

import argparse
import logging
from pathlib import Path

import numpy as np
from roman_datamodels import datamodels

from romancal.skymatch.offset_io import normalize_exposure_key, write_skyval_parquet

log = logging.getLogger("romancal")


def _conversion_from_model(model) -> float:
    photom = getattr(model.meta, "photometry", None)
    if photom is None and hasattr(model.meta, "get"):
        photom = model.meta.get("photometry")
    if photom is None:
        raise SystemExit(
            f"{getattr(model.meta, 'filename', model)} has no meta.photometry; "
            "conversion_megajanskys is required"
        )
    conv = getattr(photom, "conversion_megajanskys", None)
    if conv is None and hasattr(photom, "get"):
        conv = photom.get("conversion_megajanskys")
    if conv is None:
        raise SystemExit(
            f"{getattr(model.meta, 'filename', model)} missing "
            "photometry.conversion_megajanskys"
        )
    conv = float(conv)
    if not np.isfinite(conv) or conv <= 0:
        raise SystemExit(
            f"{getattr(model.meta, 'filename', model)} conversion_megajanskys "
            "must be finite and > 0"
        )
    return conv


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(
        description=(
            "Export segmentation skyvals to one concatenated parquet "
            "(exposure_index/healpix17/data/err + exposure_meta)."
        )
    )
    parser.add_argument(
        "inputs",
        nargs="+",
        help="Segmentation ASDF paths (shell-expand globs, e.g. path/*_segm.asdf)",
    )
    parser.add_argument(
        "-o",
        "--output",
        required=True,
        help="Output skyval parquet path",
    )
    parser.add_argument("-v", "--verbose", action="count", default=0)
    args = parser.parse_args(argv)

    level = [logging.WARNING, logging.INFO, logging.DEBUG][min(args.verbose, 2)]
    log.setLevel(level)
    if not log.handlers:
        handler = logging.StreamHandler()
        handler.setFormatter(logging.Formatter("%(levelname)s: %(message)s"))
        log.addHandler(handler)

    paths = [Path(p) for p in args.inputs]
    missing = [p for p in paths if not p.is_file()]
    if missing:
        raise SystemExit(
            f"Input file(s) not found: {', '.join(str(p) for p in missing)}"
        )

    exposures = []
    for path in paths:
        with datamodels.open(path) as model:
            if "skyvals" not in model:
                raise SystemExit(
                    f"{path} has no skyvals; run SourceCatalogStep with compute_skyvals=True"
                )
            sky = np.asarray(model.skyvals)
            cov = np.asarray(model.healpix11_cov) if "healpix11_cov" in model else None
            conv = _conversion_from_model(model)
            stem = normalize_exposure_key(path.name)
            exposures.append(
                {
                    "pixel": sky["healpix17"],
                    "value": sky["data"],
                    "unc": sky["err"],
                    "coverage": cov,
                    "filename": stem,
                    "conversion_megajanskys": conv,
                }
            )
        log.info("Loaded %s", path)

    out = write_skyval_parquet(args.output, exposures)
    log.info("Wrote %d exposure(s) to %s", len(exposures), out)


if __name__ == "__main__":
    main()
