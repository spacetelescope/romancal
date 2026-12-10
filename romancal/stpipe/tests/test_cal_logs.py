"""Tests for product calibration log policy."""

from __future__ import annotations

import logging
from typing import ClassVar

import pytest
import roman_datamodels.datamodels as rdm

from romancal.multiband_catalog import MultibandCatalogStep
from romancal.source_catalog._cal_logs import CatalogLogMixin
from romancal.source_catalog.source_catalog_step import SourceCatalogStep
from romancal.stpipe import RomanPipeline, RomanStep
from romancal.time_domain_catalog import TimeDomainCatalogStep

log = logging.getLogger("romancal.test_cal_logs")


class _CatalogStep(CatalogLogMixin, RomanStep):
    def process(self, name):
        self._log_start = len(self.log_records)
        log.info("CATALOG %s", name)
        return (
            rdm.ImageSourceCatalogModel.create_minimal(),
            rdm.SegmentationMapModel.create_minimal(),
        )


class _Pipeline(RomanPipeline):
    class_alias = "test_cal_logs_pipeline"
    step_defs: ClassVar = {"catalog": _CatalogStep}

    def process(self, names):
        log.info("BEFORE")
        products = [m for name in names for m in self.catalog.run(name)]
        log.info("AFTER")
        image = rdm.ImageModel.create_fake_data(shape=(8, 8))
        return image, *products


def _markers(model):
    """The test's own messages in the logs of a model."""
    lines = [line for line in model.meta.cal_logs if f":: {log.name} ::" in line]
    return [line.split(" :: ")[-1] for line in lines]


@pytest.mark.parametrize(
    "step_class", [SourceCatalogStep, MultibandCatalogStep, TimeDomainCatalogStep]
)
def test_catalog_steps_record_logs(step_class):
    assert issubclass(step_class, CatalogLogMixin)


def test_standalone_catalog_logs():
    for model in _CatalogStep().run("a"):
        assert _markers(model) == ["CATALOG a"]
        # standalone logs include the messages from before process
        assert any("running with args" in line for line in model.meta.cal_logs)


def test_pipeline_catalog_logs():
    """
    Purpose: in a pipeline, catalogs and segmentation maps get only the logs
    from their run of the catalog step, and images get all of the logs.
    """
    image, cat_a, segm_a, cat_b, segm_b = _Pipeline().run(["a", "b"])
    assert _markers(image) == ["BEFORE", "CATALOG a", "CATALOG b", "AFTER"]
    assert _markers(cat_a) == _markers(segm_a) == ["CATALOG a"]
    assert _markers(cat_b) == _markers(segm_b) == ["CATALOG b"]
