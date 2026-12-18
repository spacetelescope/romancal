"""Tests for product calibration log recording."""

from __future__ import annotations

import logging
from pathlib import Path
from typing import ClassVar

import pyarrow.parquet as pq
import roman_datamodels.datamodels as rdm

from romancal.stpipe import RomanPipeline, RomanStep

log = logging.getLogger("romancal.test_cal_logs")


class _CatalogStep(RomanStep):
    """Minimal step that returns catalog and segmentation products."""

    def process(self, name):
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


def test_standalone_catalog_logs():
    """
    Purpose: catalog and segmentation products receive cal_logs when a
    catalog step runs standalone.
    """
    for model in _CatalogStep().run("a"):
        assert _markers(model) == ["CATALOG a"]
        assert any("running with args" in line for line in model.meta.cal_logs)


def test_pipeline_records_cal_logs_on_catalogs_and_images():
    """
    Purpose: catalogs, segmentation maps, and images all receive cal_logs
    when produced by a pipeline (enabling catalog logging).

    Log scoping (dropping unrelated pipeline messages from catalog products)
    is deferred; this PR only turns recording on for non-image products.
    """
    image, cat_a, segm_a, cat_b, segm_b = _Pipeline().run(["a", "b"])

    assert hasattr(image.meta, "cal_logs")
    assert _markers(image) == ["BEFORE", "CATALOG a", "CATALOG b", "AFTER"]

    for model in (cat_a, segm_a, cat_b, segm_b):
        assert hasattr(model.meta, "cal_logs")
        assert any("CATALOG" in marker for marker in _markers(model))


def test_catalog_cal_logs_survive_parquet_and_datamodel_roundtrip(tmp_path):
    """
    Purpose: catalog cal_logs persist through product parquet write and
    through a roman_datamodels DataModel save/open cycle.

    Catalog products use to_parquet (schema metadata keys
    roman.meta.cal_logs.<i>). roman_datamodels does not reopen parquet as a
    DataModel, so full model reopen is via ASDF save + rdm.open.
    """
    _image, cat, _segm = _Pipeline().run(["a"])
    catalog_logs = list(cat.meta.cal_logs)
    assert _markers(cat)

    catalog = rdm.ImageSourceCatalogModel.create_fake_data()
    catalog.meta.cal_logs = list(catalog_logs)
    expected = list(catalog.meta.cal_logs)

    parquet_path = tmp_path / "catalog.parquet"
    catalog.to_parquet(parquet_path)

    recovered = _cal_logs_from_parquet(parquet_path)
    assert recovered == expected
    assert _markers_from_lines(recovered)

    asdf_path = tmp_path / "catalog.asdf"
    catalog.save(asdf_path)
    reopened = rdm.open(asdf_path)
    try:
        assert list(reopened.meta.cal_logs) == expected
        assert _markers(reopened)
    finally:
        reopened.close()


def test_segmentation_cal_logs_survive_datamodel_roundtrip(tmp_path):
    """
    Purpose: segmentation maps (ASDF products) keep cal_logs after
    roman_datamodels save and open.
    """
    _image, _cat, segm = _Pipeline().run(["a"])
    segm_logs = list(segm.meta.cal_logs)
    assert _markers(segm)

    segmentation = rdm.SegmentationMapModel.create_fake_data()
    segmentation.meta.cal_logs = list(segm_logs)
    expected = list(segmentation.meta.cal_logs)

    path = tmp_path / "segm.asdf"
    segmentation.save(path)
    reopened = rdm.open(path)
    try:
        assert list(reopened.meta.cal_logs) == expected
        assert _markers(reopened)
    finally:
        reopened.close()
