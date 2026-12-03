"""Tests for skyval export and match CLIs."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest
from roman_datamodels.datamodels import SegmentationMapModel

from romancal.scripts.export_skyvals_parquet import main as export_main
from romancal.scripts.match_skyvals_parquet import main as match_main
from romancal.skymatch.offset_io import load_offset_table, load_skyval_parquet


def _write_segm_with_skyvals(path: Path, *, with_cov: bool = True, n: int = 5) -> Path:
    """Create a minimal L2 segmentation product with skyvals."""
    model = SegmentationMapModel.create_fake_data(shape=(8, 8))
    dt = np.dtype(
        [
            ("healpix17", np.int64),
            ("data", np.float32),
            ("err", np.float32),
            ("covfrac", np.float32),
        ]
    )
    sky = np.zeros(n, dtype=dt)
    sky["healpix17"] = np.arange(n, dtype=np.int64)
    sky["data"] = np.linspace(1.0, 1.0 + 0.1 * (n - 1), n, dtype=np.float32)
    sky["err"] = np.full(n, 0.01, dtype=np.float32)
    sky["covfrac"] = np.ones(n, dtype=np.float32)
    model.skyvals = sky
    if with_cov:
        model.healpix11_cov = np.array([10, 11], dtype=np.int64)
    if "photometry" not in model.meta:
        model.meta["photometry"] = {}
    model.meta.photometry["conversion_megajanskys"] = 1.25
    model.save(path)
    return path


def test_export_main_missing_file(tmp_path):
    """Purpose: export main exits when an input path is missing."""
    with pytest.raises(SystemExit, match="not found"):
        export_main(
            ["-o", str(tmp_path / "out.parquet"), str(tmp_path / "missing.asdf")]
        )


def test_export_and_match_cli(tmp_path):
    """Purpose: export then match CLIs write concatenated skyvals and levels."""
    seg1 = _write_segm_with_skyvals(tmp_path / "exp1_segm.asdf")
    seg2 = tmp_path / "exp2_segm.asdf"
    model = SegmentationMapModel.create_fake_data(shape=(8, 8))
    dt = np.dtype(
        [
            ("healpix17", np.int64),
            ("data", np.float32),
            ("err", np.float32),
            ("covfrac", np.float32),
        ]
    )
    sky = np.zeros(5, dtype=dt)
    sky["healpix17"] = np.arange(5, dtype=np.int64)
    sky["data"] = np.linspace(1.25, 1.25 + 0.1 * 4, 5, dtype=np.float32)
    sky["err"] = np.full(5, 0.01, dtype=np.float32)
    sky["covfrac"] = 1.0
    model.skyvals = sky
    model.healpix11_cov = np.array([10, 11], dtype=np.int64)
    if "photometry" not in model.meta:
        model.meta["photometry"] = {}
    model.meta.photometry["conversion_megajanskys"] = 1.25
    model.save(seg2)

    skyvals = tmp_path / "skyvals.parquet"
    export_main(["-o", str(skyvals), str(seg1), str(seg2), "-v"])
    samples = load_skyval_parquet(skyvals)
    assert len(samples) == 2
    assert {s["filename"] for s in samples} == {"exp1", "exp2"}
    assert samples[0]["conversion_megajanskys"] == pytest.approx(1.25)
    assert "coverage" in samples[0]

    offsets = tmp_path / "offsets.parquet"
    match_main(["-o", str(offsets), str(skyvals), "-v"])
    table = load_offset_table(offsets)
    assert set(table) == {"exp1", "exp2"}


def test_export_without_cov(tmp_path):
    """Purpose: export works without healpix11_cov."""
    seg = _write_segm_with_skyvals(tmp_path / "only_segm.asdf", with_cov=False)
    skyvals = tmp_path / "out.parquet"
    export_main(["-o", str(skyvals), str(seg)])
    samples = load_skyval_parquet(skyvals)
    assert len(samples) == 1
    assert "coverage" not in samples[0]


def test_export_requires_conversion(tmp_path):
    """Purpose: export fails when conversion_megajanskys is missing."""
    path = tmp_path / "nophot_segm.asdf"
    model = SegmentationMapModel.create_fake_data(shape=(8, 8))
    dt = np.dtype(
        [
            ("healpix17", np.int64),
            ("data", np.float32),
            ("err", np.float32),
            ("covfrac", np.float32),
        ]
    )
    sky = np.zeros(3, dtype=dt)
    sky["healpix17"] = np.arange(3, dtype=np.int64)
    sky["data"] = 1.0
    sky["err"] = 0.01
    sky["covfrac"] = 1.0
    model.skyvals = sky
    model.save(path)
    with pytest.raises(SystemExit, match=r"conversion_megajanskys|photometry"):
        export_main(["-o", str(tmp_path / "out.parquet"), str(path)])
