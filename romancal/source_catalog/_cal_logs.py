"""Calibration logs for catalog and segmentation products."""

from roman_datamodels.datamodels import ImageModel, MosaicModel

from romancal.datamodels import ModelLibrary


class CatalogLogMixin:
    """
    Record a catalog step's own logs on its catalog and segmentation map.

    Steps in a pipeline share one list of log records, so each step's
    ``process`` must start with ``self._log_start = len(self.log_records)``
    to mark where its records begin. This must precede `RomanStep` in the
    bases of the step.
    """

    _log_start = 0

    def finalize_result(self, model, reference_files_used):
        super().finalize_result(model, reference_files_used)
        # Image logs are set by RomanStep.
        if model is None or isinstance(model, ImageModel | MosaicModel | ModelLibrary):
            return
        # A standalone step has the log to itself, so keep all of it.
        start = self._log_start if self.parent is not None else 0
        model.meta.cal_logs = list(self.log_records[start:])
