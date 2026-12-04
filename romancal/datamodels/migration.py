import warnings

import numpy as np
from astropy.time import Time
from roman_datamodels.datamodels import ImageModel, RampModel, ScienceRawModel

__all__ = ["update_model_version"]

# Arrays whose schema datatype changed from float32 to float16 (B15+/schema 1.6+).
_IMAGE_FLOAT16_ARRAYS = ("err", "var_poisson", "var_rnoise", "var_flat")
# Required ImageModel arrays introduced with the float16 change that cannot be
# reconstructed from older files.
_IMAGE_REQUIRED_FLOAT16_ARRAYS = ("chisq", "dumo")


class MigrationWarning(UserWarning):
    """A potentially incorrect migration was performed"""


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
        model, (ImageModel, RampModel, ScienceRawModel)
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
        isinstance(model, (ImageModel, RampModel, ScienceRawModel))
        and "wfi_acm_z_defocus_size" not in model.meta.visit
    ):
        updated_model.meta.visit.wfi_acm_z_defocus_size = None

    # old ramp files may lack meta.cal_step (required in newer schemas)
    if isinstance(model, RampModel):
        if "cal_step" not in updated_model.meta:
            warnings.warn(
                "Migration is adding meta.cal_step with all steps set to INCOMPLETE.",
                MigrationWarning,
                stacklevel=2,
            )
            updated_model.meta.cal_step = {}
        required_steps = updated_model.schema_info("required")["roman"]["meta"][
            "cal_step"
        ]["required"].info
        for step_name in required_steps:
            if step_name not in updated_model.meta.cal_step:
                updated_model.meta.cal_step[step_name] = "INCOMPLETE"

    # old ImageModel files store err/variance as float32; newer schemas require float16
    if isinstance(model, ImageModel):
        cast_names = []
        for name in _IMAGE_FLOAT16_ARRAYS:
            if name in updated_model and updated_model[name].dtype != np.float16:
                updated_model[name] = np.asarray(updated_model[name], dtype=np.float16)
                cast_names.append(name)
        if cast_names:
            warnings.warn(
                "Migration is casting arrays to float16: " + ", ".join(cast_names),
                MigrationWarning,
                stacklevel=2,
            )

        shape = updated_model.data.shape
        for name in _IMAGE_REQUIRED_FLOAT16_ARRAYS:
            if name not in updated_model:
                warnings.warn(
                    f"Migration is adding an empty {name} array.",
                    MigrationWarning,
                    stacklevel=2,
                )
                updated_model[name] = np.zeros(shape, dtype=np.float16)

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
