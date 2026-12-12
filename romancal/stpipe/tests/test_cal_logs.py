"""Tests for product calibration log policy."""

from __future__ import annotations

import logging
from pathlib import Path
from typing import ClassVar

import pyarrow.parquet as pq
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


def _markers_from_lines(lines: list[str]) -> list[str]:
    selected = [line for line in lines if f":: {log.name} ::" in line]
    return [line.split(" :: ")[-1] for line in selected]


def _cal_logs_from_parquet(path: Path) -> list[str]:
    """Rebuild meta.cal_logs from parquet schema metadata written by to_parquet."""
    meta = pq.read_schema(path).metadata or {}
    items: list[tuple[int, str]] = []
    for key, value in meta.items():
        str_key = (
            key.decode("utf-8") if isinstance(key, bytes | bytearray) else str(key)
        )
        if not str_key.startswith("roman.meta.cal_logs."):
            continue
        index = int(str_key.rsplit(".", 1)[-1])
        str_value = (
            value.decode("utf-8")
            if isinstance(value, bytes | bytearray)
            else str(value)
        )
        items.append((index, str_value))
    return [line for _, line in sorted(items)]


def _pipeline_scoped_catalog_logs():
    """Return catalog-step log lines (no pipeline BEFORE/AFTER markers)."""
    _image, cat, segm = _Pipeline().run(["a"])
    assert _markers(cat) == _markers(segm) == ["CATALOG a"]
    assert not any("BEFORE" in line or "AFTER" in line for line in cat.meta.cal_logs)
    assert not any("BEFORE" in line or "AFTER" in line for line in segm.meta.cal_logs)
    return list(cat.meta.cal_logs), list(segm.meta.cal_logs)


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


def test_catalog_cal_logs_survive_parquet_and_datamodel_roundtrip(tmp_path):
    """
    Purpose: catalog-step cal_logs persist through product parquet write and
    through a roman_datamodels DataModel save/open cycle.

    Catalog *products* use to_parquet (schema metadata keys
    roman.meta.cal_logs.<i>). roman_datamodels does not reopen parquet as a
    DataModel, so full model reopen is via ASDF save + rdm.open. Pipeline-only
    lines must stay absent on both paths.
    """
    catalog_logs, _segm_logs = _pipeline_scoped_catalog_logs()

    catalog = rdm.ImageSourceCatalogModel.create_fake_data()
    catalog.meta.cal_logs = list(catalog_logs)
    expected = list(catalog.meta.cal_logs)

    parquet_path = tmp_path / "catalog.parquet"
    catalog.to_parquet(parquet_path)

    recovered = _cal_logs_from_parquet(parquet_path)
    assert recovered == expected
    assert _markers_from_lines(recovered) == ["CATALOG a"]
    assert not any("BEFORE" in line or "AFTER" in line for line in recovered)

    # Full DataModel reopen via roman_datamodels (ASDF). Catalog parquet is
    # write-only in RDM; product-format persistence is the schema-metadata path
    # above.
    asdf_path = tmp_path / "catalog.asdf"
    catalog.save(asdf_path)
    reopened = rdm.open(asdf_path)
    try:
        assert list(reopened.meta.cal_logs) == expected
        assert _markers(reopened) == ["CATALOG a"]
        assert not any(
            "BEFORE" in line or "AFTER" in line for line in reopened.meta.cal_logs
        )
    finally:
        reopened.close()


def test_segmentation_cal_logs_survive_datamodel_roundtrip(tmp_path):
    """
    Purpose: segmentation maps (ASDF products) keep catalog-step cal_logs after
    roman_datamodels save and open.
    """
    _catalog_logs, segm_logs = _pipeline_scoped_catalog_logs()

    segmentation = rdm.SegmentationMapModel.create_fake_data()
    segmentation.meta.cal_logs = list(segm_logs)
    expected = list(segmentation.meta.cal_logs)

    path = tmp_path / "segm.asdf"
    segmentation.save(path)
    reopened = rdm.open(path)
    try:
        assert list(reopened.meta.cal_logs) == expected
        assert _markers(reopened) == ["CATALOG a"]
        assert not any(
            "BEFORE" in line or "AFTER" in line for line in reopened.meta.cal_logs
        )
    finally:
        reopened.close()
