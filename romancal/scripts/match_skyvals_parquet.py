#!/usr/bin/env python
"""
Match HEALPix skyval parquet and write a skymatch levels table.

Example
-------
$ roman_match_skyvals_parquet -o offsets.parquet skyvals.parquet
"""

from __future__ import annotations

import argparse
import logging
from pathlib import Path

from romancal.skymatch.healpix_match import match_healpix_skyvals
from romancal.skymatch.offset_io import load_skyval_parquet, write_offset_table

log = logging.getLogger("romancal")


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(
        description="Solve skymatch levels from a concatenated skyval parquet."
    )
    parser.add_argument(
        "input",
        help="Concatenated skyval parquet path from roman_export_skyvals_parquet",
    )
    parser.add_argument(
        "-o",
        "--output",
        required=True,
        help="Output offsets parquet path (filename and level columns)",
    )
    parser.add_argument("-v", "--verbose", action="count", default=0)
    args = parser.parse_args(argv)

    level = [logging.WARNING, logging.INFO, logging.DEBUG][min(args.verbose, 2)]
    log.setLevel(level)
    if not log.handlers:
        handler = logging.StreamHandler()
        handler.setFormatter(logging.Formatter("%(levelname)s: %(message)s"))
        log.addHandler(handler)

    path = Path(args.input)
    if not path.is_file():
        raise SystemExit(f"Input file not found: {path}")

    samples = load_skyval_parquet(path)
    names = [str(s["filename"]) for s in samples]
    log.info("Loaded %d exposure(s) from %s", len(samples), path)

    levels, names_out = match_healpix_skyvals(samples, names=names)
    out = write_offset_table(args.output, names_out, levels)
    log.info("Wrote levels for %d exposures to %s", len(names_out), out)


if __name__ == "__main__":
    main()
