"""CLI: download and migrate romancal regtest L1s from MAST.

See docs/roman/regtest_flight_data.rst and GitHub issue #2519 / RCAL-1468.
"""

from __future__ import annotations

import argparse
import json
import logging
import sys
from pathlib import Path

from romancal.regtest.mast_l1_fetch import (
    fetch_roles,
    load_manifest,
)


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="roman_fetch_regtest_l1s_from_mast",
        description=(
            "Download public Roman WFI UNCAL L1 products from MAST for regression "
            "tests, optionally migrating them to the current datamodel version."
        ),
    )
    parser.add_argument(
        "-o",
        "--output-dir",
        type=Path,
        default=Path("regtest_l1_mast"),
        help="Directory for downloaded (and migrated) UNCAL files "
        "(default: ./regtest_l1_mast)",
    )
    parser.add_argument(
        "--manifest",
        type=Path,
        default=None,
        help="Path to a regtest L1 manifest JSON (default: packaged manifest)",
    )
    parser.add_argument(
        "--role",
        action="append",
        dest="roles",
        default=None,
        help="Role name to fetch (repeatable). Default: all fetchable MAST roles.",
    )
    parser.add_argument(
        "--no-migrate",
        action="store_true",
        help="Skip datamodel migration after download",
    )
    parser.add_argument(
        "--overwrite",
        action="store_true",
        help="Re-download even if the destination file already exists",
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Resolve MAST products only; do not download",
    )
    parser.add_argument(
        "--list-roles",
        action="store_true",
        help="Print roles from the manifest and exit",
    )
    parser.add_argument(
        "-v",
        "--verbose",
        action="store_true",
        help="Enable debug logging",
    )
    return parser


def _print_roles(manifest) -> None:
    print(f"schema_version: {manifest.schema_version}")
    print(f"artifactory_policy: {manifest.artifactory_policy}")
    print(f"description: {manifest.description}")
    print()
    for name, role in sorted(manifest.roles.items()):
        print(f"{name}:")
        print(f"  source: {role.source}")
        print(f"  status: {role.status}")
        if role.legacy_simulated_basename:
            print(f"  legacy_simulated_basename: {role.legacy_simulated_basename}")
        if role.mast_obs_id:
            print(f"  mast.obs_id: {role.mast_obs_id}")
        if role.mast_product_filename:
            print(f"  mast.product_filename: {role.mast_product_filename}")
        if role.existing_artifactory_path:
            print(f"  existing_artifactory_path: {role.existing_artifactory_path}")
        if role.notes:
            print(f"  notes: {role.notes}")
        print()


def main(argv: list[str] | None = None) -> int:
    parser = _build_parser()
    args = parser.parse_args(argv)

    logging.basicConfig(
        level=logging.DEBUG if args.verbose else logging.INFO,
        format="%(levelname)s: %(message)s",
    )

    manifest = load_manifest(args.manifest)

    if args.list_roles:
        _print_roles(manifest)
        return 0

    results = fetch_roles(
        manifest=manifest,
        destination=args.output_dir,
        role_names=args.roles,
        migrate=not args.no_migrate,
        overwrite=args.overwrite,
        dry_run=args.dry_run,
    )
    print(json.dumps(results, indent=2, default=str))

    errors = [row for row in results if row.get("status") == "error"]
    return 1 if errors else 0


def _main(argv: list[str] | None = None) -> None:
    sys.exit(main(argv))


if __name__ == "__main__":
    _main()
