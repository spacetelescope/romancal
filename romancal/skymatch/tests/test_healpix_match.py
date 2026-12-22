"""Tests for HEALPix sky level solver and parquet offset I/O."""

from __future__ import annotations

import json

import numpy as np
import pytest
from astropy.table import Table
from roman_datamodels.datamodels import ImageModel

from romancal.datamodels import ModelLibrary
from romancal.skymatch.healpix_match import match_healpix_skyvals
from romancal.skymatch.offset_io import (
    load_offset_table,
    load_skyval_parquet,
    lookup_offset,
    normalize_exposure_key,
    offset_path_from_asn,
    write_offset_table,
    write_skyval_parquet,
)
from romancal.skymatch.skymatch_step import SkyMatchStep


def _sample(pix, value, unc=0.01, conv=1.0, coverage=None, name="x"):
    pix = np.asarray(pix, dtype=np.int64)
    value = np.asarray(value, dtype=np.float64)
    if np.ndim(value) == 0:
        value = np.full(pix.shape, float(value))
    unc_arr = np.full(pix.shape, unc, dtype=np.float64)
    out = {
        "pixel": pix,
        "value": value,
        "unc": unc_arr,
        "conversion_megajanskys": float(conv),
        "filename": name,
    }
    if coverage is not None:
        out["coverage"] = np.asarray(coverage, dtype=np.int64)
    return out


@pytest.mark.parametrize(
    ("name", "expected"),
    [
        ("a/b/c_cal.asdf", "c"),
        ("c_segm.asdf", "c"),
        ("c", "c"),
        ("test_cal.fits", "test"),
        ("path/to/test_segm.asdf", "test"),
    ],
)
def test_normalize_exposure_key(name, expected):
    """Purpose: cal/segm/path variants collapse to one offset-table key."""
    assert normalize_exposure_key(name) == expected


def test_match_healpix_two_exposures_constant_offset():
    """
    Purpose: two exposures with shared healpix cells and a constant sky delta
    recover that delta as subtractive levels (diagonal prior anchors absolute scale).
    """
    pix = np.arange(100, 200, dtype=np.int64)
    samples = [
        _sample(pix, 1.0, name="a"),
        _sample(pix, 1.25, name="b"),
    ]
    levels, names = match_healpix_skyvals(samples, names=["a", "b"])
    assert names == ["a", "b"]
    assert (levels[1] - levels[0]) == pytest.approx(0.25, abs=1e-5)
    assert np.median(samples[0]["value"] - levels[0]) == pytest.approx(
        np.median(samples[1]["value"] - levels[1]), abs=1e-5
    )


def test_match_healpix_diagonal_prior_anchors_disjoint():
    """Purpose: diagonal prior keeps disjoint components near zero level."""
    samples = [
        _sample(np.arange(0, 50), 5.0, name="a"),
        _sample(np.arange(100, 150), -3.0, name="b"),
    ]
    levels, _ = match_healpix_skyvals(samples, names=["a", "b"])
    assert np.allclose(levels, 0.0, atol=1e-6)


def test_match_healpix_min_overlap_cells():
    """Purpose: pairs below min_overlap_cells are ignored."""
    pix = np.arange(100, dtype=np.int64)
    samples = [
        _sample(pix, 1.0, name="a"),
        _sample(pix, 1.25, name="b"),
    ]
    lev_hi, _ = match_healpix_skyvals(samples, names=["a", "b"], min_overlap_cells=101)
    assert np.allclose(lev_hi, 0.0, atol=1e-6)
    lev_ok, _ = match_healpix_skyvals(samples, names=["a", "b"], min_overlap_cells=100)
    assert abs(lev_ok[1] - lev_ok[0]) == pytest.approx(0.25, abs=1e-4)


def test_match_healpix_photom_scale():
    """Purpose: conversion_megajanskys scales values before solve."""
    pix = np.arange(100, 200, dtype=np.int64)
    samples = [
        _sample(pix, 1.0, conv=2.0, name="a"),
        _sample(pix, 1.25, conv=2.0, name="b"),
    ]
    levels, _ = match_healpix_skyvals(samples, names=["a", "b"])
    assert (levels[1] - levels[0]) == pytest.approx(0.5, abs=1e-4)


def test_match_healpix_requires_conversion():
    """Purpose: missing conversion_megajanskys raises."""
    pix = np.arange(10, dtype=np.int64)
    sample = {
        "pixel": pix,
        "value": np.ones(10),
        "unc": np.full(10, 0.01),
    }
    with pytest.raises(ValueError, match="conversion_megajanskys is required"):
        match_healpix_skyvals([sample, sample], names=["a", "b"])


def test_match_healpix_all_bad_samples_zero_levels():
    """Purpose: all-bad samples yield zero levels (no usable pairs)."""
    bad = {
        "pixel": np.array([1, 2], dtype=np.int64),
        "value": np.array([1.0, 1.0], dtype=np.float64),
        "unc": np.array([np.nan, 0.0], dtype=np.float64),
        "conversion_megajanskys": 1.0,
    }
    good = _sample([1, 2, 3], 1.0, name="good")
    levels, names = match_healpix_skyvals([bad, good], names=["bad", "good"])
    assert names == ["bad", "good"]
    assert np.allclose(levels, 0.0, atol=1e-5)


def test_parquet_offset_roundtrip(tmp_path):
    """Purpose: offsets parquet stores level and loads as pipeline levels."""
    path = write_offset_table(
        tmp_path / "off.parquet",
        ["exp_a_cal.asdf", "exp_b"],
        [-0.01, 0.02],
    )
    table = load_offset_table(path)
    assert lookup_offset("exp_a_cal.asdf", table) == pytest.approx(-0.01)
    assert lookup_offset("path/exp_b_segm.asdf", table) == pytest.approx(0.02)


def test_skyval_parquet_concat_roundtrip(tmp_path):
    """Purpose: concatenated skyval parquet stores exposure_meta once per exposure."""
    pix0 = np.array([1, 2, 3], dtype=np.int64)
    pix1 = np.array([10, 11], dtype=np.int64)
    out = write_skyval_parquet(
        tmp_path / "skyvals.parquet",
        [
            {
                "pixel": pix0,
                "value": np.array([0.1, 0.2, 0.3], dtype=np.float32),
                "unc": np.full(3, 0.01, dtype=np.float32),
                "filename": "exp_a_cal.asdf",
                "conversion_megajanskys": 1.5,
                "coverage": np.array([10, 11], dtype=np.int64),
            },
            {
                "pixel": pix1,
                "value": np.array([0.4, 0.5], dtype=np.float32),
                "unc": np.full(2, 0.02, dtype=np.float32),
                "filename": "exp_b_segm.asdf",
                "conversion_megajanskys": 0.8,
            },
        ],
    )
    samples = load_skyval_parquet(out)
    assert len(samples) == 2
    assert samples[0]["filename"] == "exp_a"
    assert samples[1]["filename"] == "exp_b"
    assert samples[0]["conversion_megajanskys"] == pytest.approx(1.5)
    assert samples[1]["conversion_megajanskys"] == pytest.approx(0.8)
    np.testing.assert_array_equal(samples[0]["pixel"], pix0)
    np.testing.assert_array_equal(samples[1]["pixel"], pix1)
    np.testing.assert_array_equal(samples[0]["coverage"], [10, 11])
    assert "coverage" not in samples[1]


def test_write_skyval_rejects_duplicate_filenames(tmp_path):
    """Purpose: write_skyval_parquet crashes on duplicate normalized filenames."""
    exposures = [
        _sample([1, 2], 0.1, name="exp_a_cal.asdf"),
        _sample([3, 4], 0.2, name="path/exp_a_segm.asdf"),
    ]
    with pytest.raises(ValueError, match="duplicate exposure filename"):
        write_skyval_parquet(tmp_path / "skyvals.parquet", exposures)


def test_load_skyval_interleaved_exposure_index(tmp_path):
    """Purpose: load_skyval_parquet groups rows correctly when indices are unsorted."""
    table = Table(
        {
            "exposure_index": np.array([1, 0, 1, 0], dtype=np.int32),
            "healpix17": np.array([10, 1, 11, 2], dtype=np.int64),
            "data": np.array([0.4, 0.1, 0.5, 0.2], dtype=np.float32),
            "err": np.full(4, 0.01, dtype=np.float32),
        }
    )
    table.meta["exposure_meta"] = json.dumps(
        {
            "index": [0, 1],
            "filename": ["exp_a", "exp_b"],
            "conversion_megajanskys": [1.0, 2.0],
        }
    )
    path = tmp_path / "interleaved.parquet"
    table.write(path, format="parquet", overwrite=True)

    samples = load_skyval_parquet(path)
    assert samples[0]["filename"] == "exp_a"
    assert samples[1]["filename"] == "exp_b"
    np.testing.assert_array_equal(samples[0]["pixel"], [1, 2])
    np.testing.assert_array_equal(samples[1]["pixel"], [10, 11])
    np.testing.assert_allclose(samples[0]["value"], [0.1, 0.2])
    np.testing.assert_allclose(samples[1]["value"], [0.4, 0.5])


def test_offset_path_from_asn_top_level():
    """Purpose: top-level ASN field is returned as-is (path join via library)."""
    asn = {"skymatch_offset_file": "offsets.parquet"}
    assert offset_path_from_asn(asn) == "offsets.parquet"


def _mk_image(filename, level=0.0, shape=(20, 20), subtracted=False):
    model = ImageModel.create_fake_data(shape=shape)
    model.meta.filename = filename
    model.data = np.full(shape, level, dtype=np.float32)
    model.meta["background"] = {
        "level": None,
        "subtracted": subtracted,
        "method": "None",
    }
    model.meta.cal_step = {}
    for step_name in model.schema_info("required")["roman"]["meta"]["cal_step"][
        "required"
    ].info:
        model.meta.cal_step[step_name] = "INCOMPLETE"
    model.meta.cal_logs = []
    return model


def test_skymatch_step_offset_file(tmp_path):
    """
    Purpose: skymethod=offset_file applies parquet levels without stcal match.
    """
    off = write_offset_table(
        tmp_path / "offsets.parquet",
        ["img_a", "img_b"],
        [-0.05, 0.05],
    )
    lib = ModelLibrary(
        [
            _mk_image("img_a_cal.asdf", 10.0),
            _mk_image("img_b_cal.asdf", 10.0),
        ]
    )
    result = SkyMatchStep.call(
        lib, skymethod="offset_file", offset_file=str(off), subtract=False
    )
    with result:
        models = list(result)
        assert models[0].meta.background.method == "offset_file"
        assert models[0].meta.background.level == pytest.approx(-0.05)
        assert models[1].meta.background.level == pytest.approx(0.05)
        assert models[0].meta.background["offset_file"] == str(off)
        assert models[0].meta.cal_step.skymatch == "COMPLETE"
        for m in models:
            result.shelve(m, modify=False)


def test_skymatch_step_offset_file_ignored_unless_method(tmp_path):
    """Purpose: offset_file is ignored when skymethod is not offset_file."""
    off = write_offset_table(tmp_path / "offsets.parquet", ["img_a"], [5.0])
    lib = ModelLibrary([_mk_image("img_a_cal.asdf", 10.0)])
    result = SkyMatchStep.call(lib, offset_file=str(off), skymethod="local")
    with result:
        models = list(result)
        assert models[0].meta.background.method != "offset_file"
        assert models[0].meta.background.get("offset_file") in (None, "")
        for m in models:
            result.shelve(m, modify=False)


def test_skymatch_step_offset_file_missing_member(tmp_path):
    """Purpose: missing offset row raises a clear error."""
    off = write_offset_table(tmp_path / "offsets.parquet", ["img_a"], [0.0])
    lib = ModelLibrary(
        [
            _mk_image("img_a_cal.asdf"),
            _mk_image("img_b_cal.asdf"),
        ]
    )
    with pytest.raises(ValueError, match="No offset entry"):
        SkyMatchStep.call(lib, skymethod="offset_file", offset_file=str(off))


def test_skymatch_step_offset_file_already_subtracted(tmp_path):
    """Purpose: offset_file path errors if background already subtracted."""
    off = write_offset_table(tmp_path / "offsets.parquet", ["img_a"], [0.0])
    lib = ModelLibrary([_mk_image("img_a_cal.asdf", subtracted=True)])
    with pytest.raises(ValueError, match="already subtracted"):
        SkyMatchStep.call(lib, skymethod="offset_file", offset_file=str(off))


def test_skymatch_step_subtract_changes_data(tmp_path):
    """Purpose: subtract=True subtracts pipeline level from image data."""
    off = write_offset_table(tmp_path / "offsets.parquet", ["img_a"], [-0.05])
    lib = ModelLibrary([_mk_image("img_a_cal.asdf", 10.0)])
    result = SkyMatchStep.call(
        lib, skymethod="offset_file", offset_file=str(off), subtract=True
    )
    with result:
        models = list(result)
        assert models[0].meta.background.level == pytest.approx(-0.05)
        assert np.mean(models[0].data) == pytest.approx(10.0 - (-0.05), abs=1e-5)
        for m in models:
            result.shelve(m, modify=False)


def test_skymatch_step_offset_file_missing_path(tmp_path):
    """Purpose: missing offset_file path raises FileNotFoundError."""
    lib = ModelLibrary([_mk_image("img_a_cal.asdf")])
    with pytest.raises(FileNotFoundError, match="offset_file not found"):
        SkyMatchStep.call(
            lib,
            skymethod="offset_file",
            offset_file=str(tmp_path / "nope.parquet"),
        )


def test_load_skyval_missing_columns(tmp_path):
    """Purpose: load_skyval_parquet raises for missing required columns."""
    path = tmp_path / "bad.parquet"
    Table({"healpix17": [1]}).write(path, format="parquet", overwrite=True)
    with pytest.raises(ValueError, match="missing required column"):
        load_skyval_parquet(path)


def test_load_offset_missing_columns(tmp_path):
    """Purpose: load_offset_table raises when name or level columns are absent."""
    path = tmp_path / "bad.parquet"
    Table({"level": [0.1]}).write(path, format="parquet", overwrite=True)
    with pytest.raises(ValueError, match="missing filename column"):
        load_offset_table(path)

    Table({"filename": ["a"], "foo": [1.0]}).write(
        path, format="parquet", overwrite=True
    )
    with pytest.raises(ValueError, match="missing level column"):
        load_offset_table(path)


def test_write_offset_length_mismatch(tmp_path):
    """Purpose: write_offset_table rejects mismatched filenames/levels."""
    with pytest.raises(ValueError, match="same length"):
        write_offset_table(tmp_path / "off.parquet", ["a"], [0.1, 0.2])


def test_lookup_not_found():
    """Purpose: lookup_offset raises KeyError when not found."""
    table = {"exp_a": -0.01}
    with pytest.raises(KeyError, match="No skymatch offset"):
        lookup_offset("exp_b.asdf", table)


def test_match_healpix_empty_samples():
    """Purpose: empty samples list returns empty levels and names."""
    levels, names = match_healpix_skyvals([])
    assert len(levels) == 0
    assert names == []


def test_match_healpix_names_mismatch():
    """Purpose: names length mismatch raises ValueError."""
    samples = [_sample(np.arange(100), 1.0)]
    with pytest.raises(ValueError, match="names must match"):
        match_healpix_skyvals(samples, names=["a", "b"])
