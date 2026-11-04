import warnings
from pathlib import Path

import asdf
import numpy as np
import pytest
from astropy import units as u
from astropy.time import Time
from roman_datamodels import datamodels, dqflags
from stcal.alignment.util import sregion_to_footprint
from stcal.resample.utils import compute_mean_pixel_area

from romancal.assign_wcs.assign_wcs import add_s_region
from romancal.datamodels import ModelLibrary
from romancal.resample import ResampleStep
from romancal.resample.resample import (
    ResampleData,
    _skycell_wcs_from_asn,
    make_output_wcs,
)
from romancal.skycell import skymap
from romancal.tests.wcs_helpers import create_wcs_object


class WfiSca:
    def __init__(
        self,
        fiducial_world,
        pscale=(0.000031, 0.000031),
        shape=(100, 100),
        filename="noname",
    ):
        self.fiducial_world = fiducial_world
        self.pscale = pscale
        self.shape = shape
        self.filename = filename

    def create_image(self):
        """
        Create a dummy L2 datamodel given the coordinates of the fiducial point,
        a pixel scale, and the image shape and filename.

        Returns
        -------
        datamodels.ImageModel
            An L2 ImageModel datamodel.
        """
        rng = np.random.default_rng(seed=13)
        l2 = datamodels.ImageModel.create_fake_data(
            {
                "meta": {
                    "wcsinfo": {
                        "ra_ref": 10,
                        "dec_ref": 0,
                        "vparity": -1,
                        "v3yangle": -60,
                    },
                    "exposure": {
                        "exposure_time": 152.04000000000002,
                        "effective_exposure_time": 3.04 * 6 * 8,
                    },
                    "observation": {
                        "program": 5,
                        "execution_plan": 1,
                        "pass": 1,
                        "observation": 1,
                        "segment": 1,
                        "visit": 1,
                        "visit_file_group": 1,
                        "visit_file_sequence": 1,
                        "visit_file_activity": "01",
                        "exposure": 1,
                    },
                    "photometry": {
                        "pixel_area": None,
                    },
                },
                "data": rng.poisson(2.5, size=self.shape).astype(np.float32),
                "var_rnoise": rng.normal(1, 0.05, size=self.shape).astype(np.float32),
                "var_poisson": rng.poisson(1, size=self.shape).astype(np.float32),
                "var_flat": rng.uniform(0, 1, size=self.shape).astype(np.float32),
                # "dq": 2 ** rng.integers(3, 16, size=self.shape).astype(np.uint32),
                "dq": 2 ** rng.integers(1, 16, size=self.shape).astype(np.uint32),
            },
            shape=self.shape,
        )
        # data from WFISim simulation of SCA #01
        l2.meta.filename = self.filename
        l2.meta["wcs"] = create_wcs_object(
            fiducial_world=self.fiducial_world,
            pscale=self.pscale,
            shape=self.shape,
        )
        l2.meta.photometry.pixel_area = compute_mean_pixel_area(l2.meta.wcs, self.shape)
        model = datamodels.ImageModel(l2)
        add_s_region(model)
        return model


def _wfi_sca1():
    sca = WfiSca(
        fiducial_world=(10, 0),
        filename="r0000501001001001001_01101_0001_wfi01_cal.asdf",
    )

    return sca.create_image()


@pytest.fixture
def wfi_sca1():
    return _wfi_sca1()


def _wfi_sca2():
    sca = WfiSca(
        fiducial_world=(10.00139, 0),
        filename="r0000501001001001001_01101_0001_wfi02_cal.asdf",
    )

    return sca.create_image()


@pytest.fixture
def wfi_sca2():
    return _wfi_sca2()


def _wfi_sca3():
    sca = WfiSca(
        fiducial_world=(10.00278, 0),
        filename="r0000501001001001001_01101_0001_wfi03_cal.asdf",
    )

    return sca.create_image()


@pytest.fixture
def wfi_sca3():
    return _wfi_sca3()


def _wfi_sca4():
    sca = WfiSca(
        fiducial_world=(10, 0),
        filename="r0000501001001001001_01101_0002_wfi01_cal.asdf",
    )

    return sca.create_image()


@pytest.fixture
def wfi_sca4():
    return _wfi_sca4()


def _wfi_sca5():
    sca = WfiSca(
        fiducial_world=(10.00139, 0),
        filename="r0000501001001001001_01101_0002_wfi02_cal.asdf",
    )
    return sca.create_image()


@pytest.fixture
def wfi_sca5():
    return _wfi_sca5()


def _wfi_sca6():
    sca = WfiSca(
        fiducial_world=(10.00278, 0),
        filename="r0000501001001001001_01101_0002_wfi03_cal.asdf",
    )

    return sca.create_image()


@pytest.fixture
def wfi_sca6():
    return _wfi_sca6()


def _exposure_1(wfi_sca1, wfi_sca2, wfi_sca3):
    """Returns a list with models corresponding to a dummy exposure 1."""
    # set the same exposure time for all SCAs
    for sca in [wfi_sca1, wfi_sca2, wfi_sca3]:
        sca.meta.exposure["start_time"] = Time(
            "2020-02-01T00:00:00", format="isot", scale="utc"
        )
        sca.meta.exposure["end_time"] = Time(
            "2020-02-01T00:02:30", format="isot", scale="utc"
        )
        sca.meta.observation.exposure = 1
        sca.meta.observation.observation_id = "1"
    return [wfi_sca1, wfi_sca2, wfi_sca3]


@pytest.fixture
def exposure_1(wfi_sca1, wfi_sca2, wfi_sca3):
    return _exposure_1(wfi_sca1, wfi_sca2, wfi_sca3)


def _exposure_2(wfi_sca4, wfi_sca5, wfi_sca6):
    """Returns a list with models corresponding to a dummy exposure 2."""
    # set the same exposure time for all SCAs
    for sca in [wfi_sca4, wfi_sca5, wfi_sca6]:
        sca.meta.exposure["start_time"] = Time(
            "2020-05-01T00:00:00", format="isot", scale="utc"
        )
        sca.meta.exposure["end_time"] = Time(
            "2020-05-01T00:02:30", format="isot", scale="utc"
        )
        sca.meta.observation.exposure = 2
        sca.meta.observation.observation_id = "2"
    return [wfi_sca4, wfi_sca5, wfi_sca6]


@pytest.fixture
def exposure_2(wfi_sca4, wfi_sca5, wfi_sca6):
    """Returns a list with models corresponding to a dummy exposure 2."""
    return _exposure_2(wfi_sca4, wfi_sca5, wfi_sca6)


@pytest.fixture
def multiple_exposures(exposure_1, exposure_2):
    """Returns a list with all the datamodels from exposure 1 and 2."""
    exposure_1.extend(exposure_2)
    return exposure_1


def get_resampled_wcs_pixel_scale(wcs):
    return wcs.forward_transform.cdelt


def test_resampledata_do_drizzle_many_to_one_default_no_rotation_single_exposure(
    exposure_1,
):
    """Test that output WCS encompass the entire combined input WCS region
    by checking that its extrema fall within the output WCS footprint.

    N.B.: since we are not providing the rotation parameter for the
    make_output_wcs method, the output WCS will have
    the same orientation (i.e. same PA) as the detector axes.
    """

    input_models = ModelLibrary(exposure_1)
    output_model = ResampleStep().run(input_models)

    output_min_value = np.min(output_model.meta.wcs.footprint())
    output_max_value = np.max(output_model.meta.wcs.footprint())

    def get_footprint(model, index):
        return model.meta.wcs.footprint()

    input_wcs_list = list(input_models.map_function(get_footprint, modify=False))

    expected_min_value = np.min(np.stack(input_wcs_list))
    expected_max_value = np.max(np.stack(input_wcs_list))

    # Assert
    np.testing.assert_array_less(output_min_value, expected_min_value)
    np.testing.assert_(output_max_value > expected_max_value)


def test_resampledata_do_drizzle_many_to_one_default_no_rotation_multiple_exposures(
    multiple_exposures,
):
    """Test that output WCS encompass the entire combined input WCS region
    by checking that its extrema fall within the output WCS footprint.

    N.B.: since we are not providing the rotation parameter for the
    make_output_wcs method, the output WCS will have
    the same orientation (i.e. same PA) as the detector axes.
    """

    input_models = ModelLibrary(multiple_exposures)
    output_model = ResampleStep().run(input_models)

    output_min_value = np.min(output_model.meta.wcs.footprint())
    output_max_value = np.max(output_model.meta.wcs.footprint())

    def get_footprint(model, index):
        return model.meta.wcs.footprint()

    input_wcs_list = list(input_models.map_function(get_footprint, modify=False))

    expected_min_value = np.min(np.stack(input_wcs_list))
    expected_max_value = np.max(np.stack(input_wcs_list))

    # Assert
    np.testing.assert_array_less(output_min_value, expected_min_value)
    np.testing.assert_(output_max_value > expected_max_value)


def test_resampledata_do_drizzle_many_to_one_default_rotation_0(exposure_1):
    """Test that output WCS encompass the entire combined input WCS region
    by checking that the output WCS footprint vertices are close to the
    expected vertices for the combined input WCS footprint.

    N.B.: in this case, rotation=0 will create a WCS that will be oriented North up.
    """

    input_models = ModelLibrary(exposure_1)

    output_model = ResampleStep(rotation=0).run(input_models)

    pscale = get_resampled_wcs_pixel_scale(output_model.meta.wcs)
    output_min_value = np.min(output_model.meta.wcs.footprint())
    output_max_value = np.max(output_model.meta.wcs.footprint())

    def get_footprint(model, index):
        return model.meta.wcs.footprint()

    input_wcs_list = list(input_models.map_function(get_footprint, modify=False))

    expected_min_value = np.min(np.stack(input_wcs_list))
    expected_max_value = np.max(np.stack(input_wcs_list))

    # Assert
    assert (
        (expected_min_value - 0.5001 * pscale[0])
        <= output_min_value
        <= expected_min_value
    )
    assert (
        (expected_max_value + 0.5001 * pscale[0])
        >= output_max_value
        >= expected_max_value
    )


def test_resampledata_do_drizzle_many_to_one_default_rotation_0_multiple_exposures(
    multiple_exposures,
):
    """Test that output WCS encompass the entire combined input WCS region
    by checking that the output WCS footprint vertices are close to the
    expected vertices for the combined input WCS footprint.

    N.B.: in this case, rotation=0 will create a WCS that will be oriented North up.
    """

    input_models = ModelLibrary(multiple_exposures)
    output_model = ResampleStep(rotation=0).run(input_models)

    output_min_value = np.min(output_model.meta.wcs.footprint())
    output_max_value = np.max(output_model.meta.wcs.footprint())
    pscale = get_resampled_wcs_pixel_scale(output_model.meta.wcs)

    def get_footprint(model, index):
        return model.meta.wcs.footprint()

    input_wcs_list = list(input_models.map_function(get_footprint, modify=False))

    expected_min_value = np.min(np.stack(input_wcs_list))
    expected_max_value = np.max(np.stack(input_wcs_list))

    # Assert
    assert (
        (expected_min_value - 0.5001 * pscale[0])
        <= output_min_value
        <= expected_min_value
    )
    assert (
        (expected_max_value + 0.5001 * pscale[0])
        >= output_max_value
        >= expected_max_value
    )


def test_resampledata_do_drizzle_many_to_one_single_input_model(wfi_sca1):
    """Test that the output of resample from a single input file creates a WCS
    footprint vertices that are close to the input WCS footprint's vertices."""

    input_models = ModelLibrary([wfi_sca1])
    output_model = ResampleStep(rotation=0).run(input_models)

    flat_1 = np.sort(wfi_sca1.meta.wcs.footprint().flatten())
    flat_2 = np.sort(output_model.meta.wcs.footprint().flatten())
    pscale = get_resampled_wcs_pixel_scale(output_model.meta.wcs)

    np.testing.assert_allclose(flat_1, flat_2, atol=0.5 * pscale[0])


def test_update_exposure_times_different_sca_same_exposure(exposure_1):
    """Test that update_exposure_times is properly updating the exposure parameters
    for a set of different SCAs belonging to the same exposure."""
    input_models = ModelLibrary(exposure_1)
    output_model = ResampleStep().run(input_models)

    # these three SCAs overlap, so the max exposure time is 3x.
    # get this time within 0.1 s.
    time_difference = (
        output_model.meta.coadd_info.max_exposure_time
        - 3 * exposure_1[0].meta.exposure.effective_exposure_time
    )
    assert np.abs(time_difference) < 0.1
    assert (
        output_model.meta.coadd_info.time_first
        == exposure_1[0].meta.exposure.start_time
    )
    assert (
        output_model.meta.coadd_info.time_last == exposure_1[0].meta.exposure.end_time
    )


def test_update_exposure_times_same_sca_different_exposures(exposure_1, exposure_2):
    """Test that update_exposure_times is properly updating the exposure parameters
    for a set of the same SCA but belonging to different exposures."""
    input_models = ModelLibrary([exposure_1[0], exposure_2[0]])
    output_model = ResampleStep().run(input_models)

    with input_models:
        models = list(input_models)
        first_time = min(x.meta.exposure.start_time for x in models)
        last_time = max(x.meta.exposure.end_time for x in models)
        [input_models.shelve(model, i, modify=False) for i, model in enumerate(models)]

    # these exposures overlap perfectly so the max exposure time should
    # be equal to the individual time times two.
    time_difference = (
        output_model.meta.coadd_info.max_exposure_time
        - 2 * exposure_1[0].meta.exposure.effective_exposure_time
    )
    assert np.abs(time_difference) < 0.1

    assert output_model.meta.coadd_info.time_first == first_time

    assert output_model.meta.coadd_info.time_last == last_time

    # likewise the per-pixel median exposure time is just 2x the individual
    # sca exposure time.
    time_difference = (
        output_model.meta.coadd_info.max_exposure_time
        - 2 * exposure_1[0].meta.exposure.effective_exposure_time
    )
    assert np.abs(time_difference) < 0.1


@pytest.mark.parametrize("include_var_flat", [False])  # , True])
def test_var_flat_presence(exposure_1, include_var_flat):
    """Test that var_flat is included or excluded depending on its presence in the underlying exposures."""
    if not include_var_flat:
        exposure_1 = [e.copy() for e in exposure_1]
        for e in exposure_1:
            del e._instance["var_flat"]
            print(getattr(e, "var_flat", None))
    input_models = ModelLibrary(exposure_1)
    print("2")
    with input_models:
        models = list(input_models)
        for e in models:
            print(getattr(e, "var_flat", None))
        [input_models.shelve(e, modify=False) for e in models]
    print("1")
    output_model = ResampleStep().run(input_models)

    if not include_var_flat:
        assert not hasattr(output_model, "var_flat")
    else:
        assert hasattr(output_model, "var_flat")


def test_custom_wcs_input_small_overlap_no_rotation(wfi_sca1, wfi_sca3, tmp_path):
    """Test that resample can create a proper output in the edge case where the
    desired output WCS does not encompass the entire input datamodel but, instead, have
    just a small overlap."""
    input_models = ModelLibrary([wfi_sca1])
    wcs_path = tmp_path / "wcs.asdf"
    wcs3 = wfi_sca3.meta.wcs
    asdf.AsdfFile({"wcs": wcs3}).write_to(wcs_path)

    output_model = ResampleStep(output_wcs=str(wcs_path), rotation=0).run(input_models)

    np.testing.assert_allclose(output_model.meta.wcs(0, 0), wfi_sca3.meta.wcs(0, 0))


def test_custom_wcs_input_entire_field_no_rotation(multiple_exposures, tmp_path):
    """Test that resample can create a proper output that encompasses the entire
    combined FOV of the input datamodels."""
    input_models = ModelLibrary(multiple_exposures)

    output_wcs, _, _ = make_output_wcs(input_models, rotation=0)

    wcs_path = tmp_path / "wcs.asdf"
    asdf.AsdfFile({"wcs": output_wcs}).write_to(wcs_path)
    output_model = ResampleStep(output_wcs=str(wcs_path)).run(input_models)

    output_min_value = np.min(output_model.meta.wcs.footprint())
    output_max_value = np.max(output_model.meta.wcs.footprint())
    pscale = get_resampled_wcs_pixel_scale(output_model.meta.wcs)

    def get_footprint(model, index):
        return model.meta.wcs.footprint()

    input_wcs_list = list(input_models.map_function(get_footprint, modify=False))

    expected_min_value = np.min(np.stack(input_wcs_list))
    expected_max_value = np.max(np.stack(input_wcs_list))

    assert (
        (expected_min_value - 0.5001 * pscale[0])
        <= output_min_value
        <= expected_min_value
    )
    assert (
        (expected_max_value + 0.5001 * pscale[0])
        >= output_max_value
        >= expected_max_value
    )


@pytest.mark.parametrize("weight_type", ["ivm", "exptime", "ivm-sky"])
def test_resampledata_do_drizzle_default_single_exposure_weight_array(
    exposure_1,
    weight_type,
):
    """Test that resample methods return non-empty weight arrays."""

    input_models = ModelLibrary(exposure_1)
    good_bits = sum([2**i for i in range(3, 16)])

    output_model = ResampleStep(
        weight_type=weight_type, good_bits=str(good_bits)
    ).run(input_models)
    assert np.any(output_model.weight > 0)




def test_l3_wcsinfo(multiple_exposures):
    """Test the population of the Level 3 wcsinfo block"""
    expected = {
        "ra_ref": 10.00292450000052,
        "dec_ref": 0.001534500000533253,
        "x_ref": 106.4579605214774,
        "y_ref": 80.66617532540977,
        "pixel_scale_ref": 3.100000000097307e-05,
        "pixel_scale": 3.099999999719185e-05,
        "image_shape": (161, 213),
        "ra": 10.002930353020417,
        "dec": 0.0015101325554100666,
        "orientation": 20.999999978134802,
        "orientation_ref": 20.99999999880985,
        "projection": "TAN",
        "s_region": (
            "POLYGON ICRS  10.005118262 -0.002002769 10.006906876 "
            "0.002656731 10.000742444 0.005023034 9.998953830 0.000363534"
        ),
        "data_release_id": "p",
    }

    input_models = ModelLibrary(multiple_exposures)
    output_model = ResampleStep().run(input_models)

    assert output_model.meta.wcsinfo.projection == expected["projection"]
    output_s_region_str = output_model.meta.wcsinfo.s_region
    assert output_s_region_str.startswith("POLYGON ICRS")
    output_footprint = sregion_to_footprint(output_s_region_str)
    expected_footprint = sregion_to_footprint(expected["s_region"])
    assert np.allclose(output_footprint, expected_footprint, 0.001)
    assert output_model.meta.data_release_id == expected["data_release_id"]
    for key in expected.keys():
        if key not in ["projection", "s_region", "data_release_id"]:
            assert np.allclose(output_model.meta.wcsinfo[key], expected[key])


def test_resample_pixel_scale_units(wfi_sca1):
    """
    Test that the input pixel_scale is in units of arcseconds.
    """
    pixel_scale = (0.05 * u.arcsec).value
    output_model = ResampleStep.call(wfi_sca1, pixel_scale=pixel_scale)
    coords = output_model.meta.wcs.pixel_to_world((100, 100), (100, 101))
    pscale = coords[0].separation(coords[1]).to(u.arcsec).value
    np.testing.assert_allclose(pscale, pixel_scale)


@pytest.mark.parametrize(
    "error",
    [
        ValueError("cannot extract skycell information from an association"),
        KeyError("missing skycell name"),
    ],
    ids=["value_error", "key_error"],
)
def test_resampledata_init_catches_skycell_lookup_errors(wfi_sca1, monkeypatch, error):
    """Purpose: ValueError/KeyError from skycell lookup fall back to make_output_wcs."""
    input_models = ModelLibrary([wfi_sca1])
    expected_wcs, expected_ps, expected_ratio = make_output_wcs(input_models)

    def _raise_from_asn(asn):
        raise error

    monkeypatch.setattr(
        "romancal.resample.resample._skycell_wcs_from_asn",
        _raise_from_asn,
    )

    resamp = ResampleData(
        input_models=input_models,
        output_wcs=None,
        pixfrac=1.0,
        kernel="square",
        fillval="NAN",
        weight_type="ivm",
        good_bits="~DO_NOT_USE",
        enable_ctx=True,
        enable_var=True,
        compute_err="from_var",
        compute_exptime=True,
        blend_meta=True,
        resample_on_skycell=True,
    )

    assert resamp._output_wcs.array_shape == expected_wcs.array_shape
    np.testing.assert_allclose(resamp._output_pixel_scale, expected_ps)
    np.testing.assert_allclose(resamp._pixel_scale_ratio, expected_ratio)


@pytest.fixture(scope="module")
def skymap_subset():
    sm = skymap.SkyMap(
        Path(skymap.__file__).parent / "tests" / "data" / "skymap_subset.asdf"
    )
    yield sm
    sm.model.close()


def test_skycell_wcs_from_asn(skymap_subset):
    """the WCS comes from the association's skycell_wcs_info, not the name"""
    skycell = skymap.SkyCells.from_names(["000p86x38y69"], skymap=skymap_subset)
    wcs_info = skycell.wcs_infos[0]
    expected = skycell.wcs[0](1000, 2000)

    def wcs_from(wcs_info):
        return _skycell_wcs_from_asn({"skycell_wcs_info": wcs_info})

    wcsobj = wcs_from(wcs_info)
    assert wcsobj.array_shape == (wcs_info["ny"], wcs_info["nx"])
    np.testing.assert_allclose(wcsobj(1000, 2000), expected)

    # the recorded parity is used, not that of the current skymap
    flipped = {**wcs_info, "vparity": -wcs_info["vparity"]}
    flipped_result = wcs_from(flipped)(1000, 2000)
    assert not np.allclose(flipped_result, expected)

    # without a recorded parity, the original +1 convention applies
    unrecorded = {k: v for k, v in wcs_info.items() if k != "vparity"}
    with pytest.warns(UserWarning, match="old mirror-image parity"):
        np.testing.assert_allclose(wcs_from(unrecorded)(1000, 2000), flipped_result)

    # the standard parity builds without a warning
    with warnings.catch_warnings():
        warnings.simplefilter("error", UserWarning)
        wcs_from({**wcs_info, "vparity": -1})


def test_skycell_wcs_from_asn_target(skymap_subset):
    """without wcs info, the skycell is looked up by its target name"""
    asn = {"skycell_wcs_info": "none", "target": "000p86x38y69"}
    wcsobj = _skycell_wcs_from_asn(asn, skymap=skymap_subset)
    expected = skymap.SkyCells.from_names(["000p86x38y69"], skymap=skymap_subset)
    np.testing.assert_allclose(wcsobj(1000, 2000), expected.wcs[0](1000, 2000))

    with pytest.raises(ValueError):
        _skycell_wcs_from_asn({"skycell_wcs_info": "none", "target": "none"})
def _wfi_sca7():
    sca = WfiSca(
        fiducial_world=(270, 66),
        filename="r0000501001001001001_01101_0002_wfi04_cal.asdf",
    )

    return sca.create_image()

#pytest.fixture
def wfi_sca7():
    sca_model = _wfi_sca7()
    print(f"XXX sca_model.dq = {sca_model.dq}")
    print(f"XXX np.sum(sca_model.dq) = {np.sum(sca_model.dq)}")
    print(f"XXX np.sum(sca_model.dq & dqflags.pixel.JUMP_DET) = {np.sum(sca_model.dq & dqflags.pixel.JUMP_DET)}")
    print(f"XXX np.sum(sca_model.dq & dqflags.pixel.SATURATED) = {np.sum(sca_model.dq & dqflags.pixel.SATURATED)}")
    print(f"XXX np.sum(sca_model.dq & dqflags.pixel.AD_FLOOR) = {np.sum(sca_model.dq & dqflags.pixel.AD_FLOOR)}")

    sca_model.meta.wcsinfo.ra_ref = 270
    sca_model.meta.wcsinfo.dec_ref = 66
#    sca_model.meta.wcsinfo.vparity = -1
#    sca_model.meta.wcsinfo.v3yangle = 0
#    sca_model.meta.wcsinfo.roll_ref = 0

    return sca_model

# @pytest.mark.parametrize("propagate_dq", [None, "0", "JUMP_DET | SATURATED"])
@pytest.mark.parametrize("propagate_dq", ["JUMP_DET | SATURATED"])
def test_resampledata_propagate_dq(
    propagate_dq,
):
    """Test that resample methods return non-empty weight arrays."""

    # input_models = ModelLibrary([exposure_1[0], exposure_1[0]])
    # input_models = ModelLibrary([exposure_1[2]])
    # input_models = ModelLibrary([_wfi_sca7(), _wfi_sca7()])
    input_models = ModelLibrary([wfi_sca7(), wfi_sca7()])

    # def _wfi_sca1():
    # sca = WfiSca(
    #     fiducial_world=(10, 0),
    #     filename="r0000501001001001001_01101_0001_wfi01_cal.asdf",
    # )

    # return sca.create_image()

    # if propagate_dq == "JUMP_DET | SATURATED":
    #     with input_models:
    #         for model in input_models:
    #             print(f"XXX model.dq = {model.dq}")
    #             input_models.shelve(model, modify=True)

    #     with input_models:
    #         image_dq = input_models.borrow(0)


    output_model = ResampleStep(
        propagate_dq=propagate_dq,
    ).run(input_models)

    # if propagate_dq:
    #     assert np.bitwise_or.reduce(output_model.dq, axis=(0, 1)) == good_bits
    if propagate_dq == "JUMP_DET | SATURATED":
        with input_models:
            model = input_models.borrow(0)
            assert np.all(output_model.dq & (dqflags.pixel.JUMP_DET | dqflags.pixel.SATURATED)) == np.all(model.dq & (dqflags.pixel.JUMP_DET | dqflags.pixel.SATURATED))
            print(f"XXX np.sum(model.dq & dqflags.pixel.JUMP_DET)) = {np.sum(model.dq & dqflags.pixel.JUMP_DET)}")
            print(f"XXX np.sum(model.dq & dqflags.pixel.SATURATED)) = {np.sum(model.dq & dqflags.pixel.SATURATED)}")

            print(f"XXX np.sum(model.dq & (dqflags.pixel.JUMP_DET | dqflags.pixel.SATURATED))) = {np.sum(model.dq & (dqflags.pixel.JUMP_DET | dqflags.pixel.SATURATED))}")
            print(f"XXX np.sum(output_model.dq & (dqflags.pixel.JUMP_DET | dqflags.pixel.SATURATED))) = {np.sum(output_model.dq & (dqflags.pixel.JUMP_DET | dqflags.pixel.SATURATED))}")
            input_models.shelve(model, modify=False)
        print(f"XXX output_model.dq = {output_model.dq}")

    else:
        assert "dq" not in output_model
