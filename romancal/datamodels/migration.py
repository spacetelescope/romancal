import contextlib
import warnings

import numpy as np
from astropy.time import Time
from roman_datamodels.datamodels import (
    DowngradeWarning,
    ImageModel,
    RampModel,
    ScienceRawModel,
)

__all__ = ["update_model_version"]


class MigrationWarning(UserWarning):
    """A potentially incorrect migration was performed"""


@contextlib.contextmanager
def _error_on_downgrade(error):
    """
    Context to optionally convert DowngradeWarning into an error.

    Parameters
    ----------
    error : bool
        If true, turn DowngradeWarnings into errors.
    """
    if error:
        with warnings.catch_warnings():
            warnings.simplefilter("error", DowngradeWarning)
            yield
    else:
        yield


def update_model_version(model, *, close_on_update=False):
    """
    Update a DataModel instance to the newest version.

    If the DataModel is already the newest (tag) version return
    the same DataModel instance.

    Parameters
    ----------
    close_on_update : bool, optional
        If enabled, call model.close if an updated (and copied)
        DataModel is returned.

    Returns
    -------
    DataModel
        Either the provided DataModel or an updated (copy).
    """
    if model.tag == model._node_type._default_tag:
        return model

    updated_model = model.__class__.create_from_model(model)

    # old files (<B20) used a custom Time class
    if type(updated_model.meta.file_date) is not Time:
        updated_model.meta.file_date = Time(updated_model.meta.file_date)

    # old files (<B21) lack WFI_parallel
    if ("wfi_parallel" not in model.meta.get("observation", {})) and (
        visit_file_sequence := model.meta.get("observation", {}).get(
            "visit_file_sequence", None
        )
    ):
        updated_model.meta.observation.wfi_parallel = visit_file_sequence > 1

    # old files (<B21) lack HGA_move
    if isinstance(
        model, (ImageModel, ScienceRawModel)
    ) and "hga_move" not in model.meta.get("exposure", "hga_move"):
        warnings.warn(
            "Migration is adding keyword hga_move to the exposure "
            "block and arbitrarily setting it to False.",
            MigrationWarning,
            stacklevel=2,
        )
        updated_model.meta.exposure.hga_move = False

    # old files (<B21) may have lower case psf_match_reference_filter
    if "psf_match_reference_filter" in model.get("meta", {}):
        updated_model.meta.psf_match_reference_filter = (
            updated_model.meta.psf_match_reference_filter.upper()
        )

    # old files (<B24) lack dq2 / pixeldq2
    for model_type, dq_name, dq2_name in (
        (ImageModel, "dq", "dq2"),
        (RampModel, "pixeldq", "pixeldq2"),
    ):
        if isinstance(model, model_type) and dq_name in model and dq2_name not in model:
            warnings.warn(
                f"Migration is adding an empty {dq2_name} array.",
                MigrationWarning,
                stacklevel=2,
            )
            updated_model[dq2_name] = np.zeros_like(model[dq_name])

    # old files (<B24) lack wfi_acm_z_defocus_size
    if (
        isinstance(model, (ImageModel, ScienceRawModel))
        and "wfi_acm_z_defocus_size" not in model.meta.visit
    ):
        updated_model.meta.visit.wfi_acm_z_defocus_size = None

    new_ref_files = [
        "darkdecaysignal",
        "integralnonlinearity",
        "inverselinearity",
        "bam",  # added in B24
    ]
    ref_file = model.meta.get("ref_file", None)
    if ref_file is not None:
        for new_file in new_ref_files:
            if new_file not in ref_file:
                setattr(updated_model.meta.ref_file, new_file, "?")

    if close_on_update:
        model.close()

    return updated_model
