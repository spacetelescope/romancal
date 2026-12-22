from __future__ import annotations

import logging
from typing import TYPE_CHECKING

import roman_datamodels as rdm

from romancal.datamodels.fileio import open_dataset
from romancal.refpix import refpix
from romancal.stpipe import RomanStep

if TYPE_CHECKING:
    from typing import ClassVar

__all__ = ["RefPixStep"]

log = logging.getLogger(__name__)
log.setLevel(logging.DEBUG)


class RefPixStep(RomanStep):
    """
    RefpixStep: Module for correcting the the science data using the reference
        pixels
    """

    class_alias = "refpix"

    spec = """
    remove_offset = boolean(default=True) # Turn on or off removing the data offset
    # prior to the reference pixel correction, then returning the offset afterwords.
    remove_trends = boolean(default=True) # Turn on or off removing the boundary
    # linear trends
    cosine_interpolate = boolean(default=True) # Turn on or off the cosine
    # interpolation of the reference pixels
    fft_interpolate = boolean(default=True) # Turn on or off the FFT interpolation
    # of the reference pixel padded values.
    weight_mode = string(default='dynamic') # Toggle static vs dynamic masking
    sigma_thresh = float(default=3.5) # Outlier detection threshold
    sigma_width = float(default=1.0) # Continuous taper width
    smooth_sigma = float(default=12.0) # Gaussian smoothing factor
    """

    reference_file_types: ClassVar = ["refpix"]

    def process(self, dataset):
        """
        Perform the reference pixel correction
        """

        # open the input data model
        log.debug(f"Opening the science data: {dataset}")
        datamodel = open_dataset(
            dataset,
            update_version=self.update_version,
            downgrade_version=self.downgrade_version,
        )

        # Get the reference file
        ref_file = self.get_reference_file(datamodel, "refpix")

        # Check for a valid reference file
        if ref_file == "N/A":
            log.warning("No REFPIX reference file found")
            log.warning("Reference pixel correction step will be skipped")
            datamodel.meta.cal_step.refpix = "SKIPPED"
            return datamodel

        log.debug(f"Opening the reference file: {ref_file}")
        with rdm.open(ref_file) as refs:
            # Run the correction
            log.debug("Running the reference pixel correction")
            refpix.run_steps(
                datamodel,
                refs,
                remove_offset=self.remove_offset,
                remove_trends=self.remove_trends,
                cosine_interpolate=self.cosine_interpolate,
                fft_interpolate=self.fft_interpolate,
                weight_mode=self.weight_mode,
                sigma_thresh=self.sigma_thresh,
                sigma_width=self.sigma_width,
                smooth_sigma=self.smooth_sigma,
            )
            # Update the step status
            datamodel.meta.cal_step["refpix"] = "COMPLETE"
            if self.save_results:
                try:
                    self.suffix = "refpix"
                except AttributeError:
                    self["suffix"] = "refpix"
        return datamodel
