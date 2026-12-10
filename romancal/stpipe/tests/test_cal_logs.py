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


def test_catalog_cal_logs_survive_parquet_roundtrip(tmp_path):
    """
    Purpose: catalog-step cal_logs remain recoverable after parquet save/reopen.

    Catalog products are written with to_parquet, which flattens meta.cal_logs
    into schema metadata keys roman.meta.cal_logs.<i>. Pipeline-only log lines
    must not appear on the catalog product before or after the round-trip.
    """
    _image, cat, _segm, *_rest = _Pipeline().run(["a"])
    assert _markers(cat) == ["CATALOG a"]
    assert not any("BEFORE" in line or "AFTER" in line for line in cat.meta.cal_logs)

    # create_minimal catalogs from the stub step are not parquet-complete;
    # transfer the step-scoped logs onto a fake-data catalog product.
    catalog = rdm.ImageSourceCatalogModel.create_fake_data()
    catalog.meta.cal_logs = list(cat.meta.cal_logs)
    expected = list(catalog.meta.cal_logs)

    path = tmp_path / "catalog.parquet"
    catalog.to_parquet(path)

    recovered = _cal_logs_from_parquet(path)
    assert recovered == expected
    assert _markers_from_lines(recovered) == ["CATALOG a"]
    assert not any("BEFORE" in line or "AFTER" in line for line in recovered)


def _markers_from_lines(lines: list[str]) -> list[str]:
    selected = [line for line in lines if f":: {log.name} ::" in line]
    return [line.split(" :: ")[-1] for line in selected]
