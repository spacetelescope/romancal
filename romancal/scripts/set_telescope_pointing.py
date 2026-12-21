#!/usr/bin/env python

"""
Set the initial world coordinate system for Roman exposures.

The Roman engineering database is queried for the Roman Space Telescope observatory
orientation parameters, and converts that orientation to a WCS
for a list of exposures.
"""

# Licensed under a 3-clause BSD style license - see LICENSE

import argparse
import logging
import warnings

import romancal.orientation._lib as olib
import romancal.orientation.set_telescope_pointing as stp
from romancal.lib.engdb.engdb_tools import AVAILABLE_SERVICES


def _main():
    """Set the initial world coordinate system."""
    parser = argparse.ArgumentParser(
        description=(
            "Update basic WCS information in Roman exposures from the engineering database."
            " For detailed information, see"
            " https://roman-pipeline.readthedocs.io/en/latest/roman/orientation/set_telescope_pointing.html"
        )
    )
    parser.add_argument(
        "exposure", type=str, nargs="+", help="List of Roman exposures to update."
    )
    parser.add_argument(
        "--allow-default",
        action="store_true",
        help="DEPRECATED See `--use-existing-meta`",
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Perform all actions but do not save the results",
    )
    parser.add_argument(
        "--override-bam",
        dest="bam_ref",
        type=str,
        default=None,
        help="Use specified file instead of retrieving the BAM reference from CRDS",
    )
    parser.add_argument(
        "--override-distortion",
        dest="distortion_ref",
        type=str,
        default=None,
        help="Use specified file instead of retrieving the DISTORTION reference from CRDS",
    )
    parser.add_argument(
        "--override-target-distortion",
        dest="distortion_target_ref",
        type=str,
        default=None,
        help="Use specified file instead of retrieving the DISTORTION reference for the target aperture from CRDS",
    )
    parser.add_argument(
        "-q",
        "--quaternion",
        dest="default_quaternion",
        type=float,
        nargs=4,
        metavar=("Q1", "Q2", "Q3", "Q4"),
        default=None,
        help="Default orientation quaternion if no engineering database information is found.",
    )
    parser.add_argument(
        "--service",
        type=str,
        default="mast",
        choices=[name for name in AVAILABLE_SERVICES],
        help="Database service to use. Default: %(default)s",
    )
    parser.add_argument(
        "--tolerance",
        type=int,
        default=60,
        help="Seconds beyond the observation time to search for telemetry. Default: %(default)s",
    )
    parser.add_argument(
        "--use-existing-meta",
        action="store_true",
        help="If pointing information cannot be determine, use the quaternion from the meta, if present.",
    )
    parser.add_argument(
        "-v",
        "--verbose",
        action="count",
        default=0,
        help="Increase verbosity. Specifying multiple times adds more output.",
    )

    # Arguments pertinent only to the EngdbMast service.
    if "mast" in AVAILABLE_SERVICES:
        parser.add_argument(
            "--eng-base-url",
            type=str,
            default=None,
            help=(
                "URL of the engineering database."
                " If not specified, the environment variable 'ENG_BASE_URL' is used."
                " Otherwise, a hardwired default is used."
            ),
        )
        parser.add_argument(
            "--eng-data-uri",
            dest="data_uri",
            type=str,
            default=None,
            help=(
                "The URI component required to retrieve the engineering data."
                " If not specified, the environment variable 'ENG_DATA_URI' is used."
                " Otherwise, a hardwired default is used."
            ),
        )
        parser.add_argument(
            "--eng-meta-uri",
            dest="meta_uri",
            type=str,
            default=None,
            help=(
                "The URI component required to retrieve the engineering metadata."
                " If not specified, the environment variable 'ENG_META_URI' is used."
                " Otherwise, a hardwired default is used."
            ),
        )
        parser.add_argument(
            "--token",
            type=str,
            default=None,
            help=(
                "MAST token to use for access."
                " If not specified, the environment variable 'MAST_API_TOKEN' is used."
                " Otherwise, no token is used."
            ),
        )
        parser.add_argument(
            "--rsdp-auth", action="store_true", help="Use RSDP authentication"
        )

    # Arguments pertinent only to the EngdbEDP service
    if "edp" in AVAILABLE_SERVICES:
        parser.add_argument(
            "--environment",
            type=str,
            default="test",
            choices=["dev", "test", "int", "ops"],
            help="Operational environment in use. Default: %(default)s",
        )
        parser.add_argument(
            "--path-to-cc",
            type=str,
            help="Full path to the required kerberos authentication keytab file",
        )

    args = parser.parse_args()

    # Set output detail.
    logger = logging.getLogger("romancal")
    logger_handler = logging.StreamHandler()
    logger.addHandler(logger_handler)
    logger_format_debug = logging.Formatter(
        "%(levelname)s:%(filename)s::%(funcName)s: %(message)s"
    )
    level = olib.LOGLEVELS[min(len(olib.LOGLEVELS) - 1, args.verbose)]
    logger.setLevel(level)
    if level <= logging.DEBUG:
        logger_handler.setFormatter(logger_format_debug)
    logger.info("set_telescope_pointing called with args %s", args)

    # Deprecate allow-default
    if args.allow_default:
        warnings.warn(
            "`--allow-default` has been deprecated. See `--use-existing-meta`",
            DeprecationWarning,
            stacklevel=2,
        )
        warnings.warn("Will set --use-existing-meta", stacklevel=2)
        args.use_existing_meta = args.allow_default

    # Gather the service-specific args
    service_kwargs = {"service": args.service}
    for arg in [
        "eng_base_url",
        "data_uri",
        "meta_uri",
        "environment",
        "path_to_cc",
        "token",
        "rsdp_auth",
    ]:
        try:
            service_kwargs[arg] = getattr(args, arg)
        except AttributeError:
            pass

    # Calculate WCS for all inputs.
    for filename in args.exposure:
        logger.info("")
        logger.info("------")
        logger.info(f"Setting pointing for {filename}")

        try:
            stp.add_wcs(
                filename,
                dry_run=args.dry_run,
                # all keyword arguments below are defined in
                # set_telescope_pointing.TransformParameters
                bam_ref=args.bam_ref,
                default_quaternion=args.default_quaternion,
                distortion_ref=args.distortion_ref,
                distortion_target_ref=args.distortion_target_ref,
                service_kwargs=service_kwargs,
                use_existing_meta=args.use_existing_meta,
                tolerance=args.tolerance,
            )
        except (TypeError, ValueError) as exception:
            logger.warning("Cannot determine pointing information: %s", str(exception))
            logger.exception("Full trace:")


if __name__ == "__main__":
    _main()
