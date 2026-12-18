"""
Unit tests for the Roman source detection step code
"""

from copy import deepcopy

import numpy as np
import pytest
import roman_datamodels as rdm
from astropy import units as u
from astropy.convolution import convolve
from astropy.modeling.models import Gaussian2D
from astropy.stats import mad_std
from astropy.table import QTable
from astropy.time import Time
from numpy.testing import assert_allclose
from photutils.psf import GriddedPSFModel, ImagePSF
from roman_datamodels.datamodels import EpsfRefModel, ImageModel, MosaicModel
from stpipe.crds_client import get_multiple_reference_paths

try:
    from photutils.simulation import make_image
except ImportError:  # photutils < 3.2
    from photutils.datasets import make_model_image as make_image

from romancal.source_catalog._calibrate import open_psf_model
from romancal.source_catalog._wcs_utils import pixel_area_from_wcs
from romancal.source_catalog.psf import (
    _azimuthally_average_via_fft,
    _central_stamp,
    _create_convolution_kernel,
    _downsample_by_interpolation,
    _evaluate_gaussian_fft,
    _get_jitter_params,
    _PSFCatalog,
    add_jitter,
    get_gridded_psf_model,
    render_stamp,
)

n_trials = 15
image_model_shape = (50, 50)
rng = np.random.default_rng(0)


@pytest.fixture(scope="module")
def setup_inputs(
    shape=image_model_shape,
    noise=1.0,
    seed=None,
):
    """
    Return ImageModel of level 2 image.
    """
    mod = ImageModel.create_fake_data(shape=shape)
    mod.meta.exposure.start_time = Time(
        "2024-01-03T00:00:00.0", format="isot", scale="utc"
    )
    mod.data = np.ones(shape, dtype=np.float32)
    mod.meta.filename = "filename"
    mod.meta.instrument["optical_element"] = "F087"

    # add noise to data
    if noise is not None:
        setup_rng = np.random.default_rng(seed or 19)
        mod.data = setup_rng.normal(scale=noise, size=shape).astype("float32")
        mod.err = noise * (np.ones(shape, dtype=np.float32) * u.DN / u.s).value

    # add dq array
    mod.dq = np.zeros(shape, dtype=np.uint32)

    crds_parameters = mod.get_crds_parameters()
    crds_ref_file = get_multiple_reference_paths(
        crds_parameters, reference_file_types=["epsf"], observatory="roman"
    )
    psf_ref_file = crds_ref_file["epsf"]
    psf_ref_model_f087 = rdm.open(psf_ref_file)

    # compute gridded PSF model:
    psf_model = get_gridded_psf_model(psf_ref_model_f087)

    crds_parameters["meta.instrument.optical_element"] = "F184"
    crds_ref_file = get_multiple_reference_paths(
        crds_parameters, reference_file_types=["epsf"], observatory="roman"
    )
    psf_ref_file = crds_ref_file["epsf"]
    psf_ref_model_f184 = rdm.open(psf_ref_file)

    return dict(
        image=mod,
        psf_model=psf_model,
        psf_ref_model_f087=psf_ref_model_f087,
        psf_ref_model_f184=psf_ref_model_f184,
    )


def add_sources(image_model, psf_model, x_true, y_true, flux_true, background=10):
    params_table = QTable()
    params_table["x_0"] = np.atleast_1d(x_true)
    params_table["y_0"] = np.atleast_1d(y_true)
    params_table["flux"] = np.atleast_1d(flux_true)

    shape = image_model.data.shape
    image = make_image(shape, psf_model, params_table, model_shape=(19, 19))
    image += rng.normal(background, image_model.err, size=shape)

    image_model.data = image * np.ones_like(image_model.data)


@pytest.mark.parametrize(
    "dx, dy, true_flux",
    list(
        zip(
            rng.uniform(-1, 1, n_trials),
            rng.uniform(-1, 1, n_trials),
            np.geomspace(1_000, 100_000, n_trials),
            strict=False,
        )
    ),
)
def test_psf_fit(setup_inputs, dx, dy, true_flux):
    image_model = setup_inputs["image"]
    psf_model = setup_inputs["psf_model"]
    psf_ref_model = setup_inputs["psf_ref_model_f087"]
    image_model = deepcopy(image_model)

    # add synthetic sources to the ImageModel:
    true_x = image_model_shape[0] / 2 + dx
    true_y = image_model_shape[1] / 2 + dy
    add_sources(image_model, psf_model, true_x, true_y, true_flux, background=0)
    init_data_stddev = np.std(image_model.data)

    # fit the PSF to the ImageModel:
    xypos = np.array([[true_x, true_y]])
    catalog = _PSFCatalog(image_model, psf_ref_model, xypos)

    # difference between input and output, normalized by the
    # uncertainty. Has units of sigma:
    delta_x = np.abs(true_x - catalog.x_psf.value) / catalog.x_psf_err.value
    delta_y = np.abs(true_y - catalog.y_psf.value) / catalog.y_psf_err.value

    sigma_threshold = 3.5
    assert np.all(delta_x < sigma_threshold)
    assert np.all(delta_y < sigma_threshold)

    # now check that the uncertainties aren't way too large, which could cause
    # the above test to pass even when the fits are bad. Use overly-simple
    # approximation that astrometric uncertainty be proportional to the
    # PSF's FWHM / SNR:
    approx_snr = true_flux / init_data_stddev
    approx_fwhm = 1
    approx_centroid_err = approx_fwhm / approx_snr

    # centroid err heuristic above is an underestimate, so we scale it up:
    scale_factor_approx = 2

    assert np.all(catalog.x_psf_err.value < scale_factor_approx * approx_centroid_err)
    assert np.all(catalog.y_psf_err.value < scale_factor_approx * approx_centroid_err)

    # the sky errors are the pixel errors scaled by the pixel scale of
    # this undistorted, square-pixel WCS
    pixel_scale = np.sqrt(
        pixel_area_from_wcs(
            image_model.meta.wcs, catalog.x_psf.value, catalog.y_psf.value
        )
    )
    assert u.allclose(
        catalog.ra_psf_err, catalog.x_psf_err.value * pixel_scale, rtol=1e-3
    )
    assert u.allclose(
        catalog.dec_psf_err, catalog.y_psf_err.value * pixel_scale, rtol=1e-3
    )


# new routines: render_stamp, _get_jitter_params, _evaluate_gaussian_fft, add_jitter
def test_psf_fit_position_bounds(setup_inputs):
    """
    The fitted position must stay within 2.5 pixels of the initial
    position along each axis, and a fit that ends at the bound must be
    flagged.
    """
    image_model = deepcopy(setup_inputs["image"])
    psf_model = setup_inputs["psf_model"]
    psf_ref_model = setup_inputs["psf_ref_model_f087"]

    true_x = image_model_shape[0] / 2 + 0.2
    true_y = image_model_shape[1] / 2 - 0.3
    add_sources(image_model, psf_model, true_x, true_y, 100_000, background=0)

    # The first initial position is close to the star. The second is 3
    # pixels away in x, so the fit moves toward the star until it is
    # stopped by the bound. A star much farther away falls outside the
    # fit region and the fit does not reach it.
    xy_bounds = 2.5
    offset = 3.0
    near_bound_flag = 32
    for x_init, at_bound in ((true_x + 0.3, False), (true_x + offset, True)):
        catalog = _PSFCatalog(image_model, psf_ref_model, np.array([[x_init, true_y]]))
        shift = catalog.x_psf.value[0] - x_init
        assert np.abs(shift) <= xy_bounds + 1e-6
        assert bool(catalog.psf_flags[0] & near_bound_flag) == at_bound
        if at_bound:
            assert_allclose(shift, -xy_bounds, atol=1e-3)
        else:
            assert_allclose(catalog.x_psf.value[0], true_x, atol=0.05)


def test_render_stamp(setup_inputs):
    # some basic tests that we can render a psf
    psf_model = setup_inputs["psf_model"]
    stamp = render_stamp(2000, 2000, psf_model, 19)
    assert 0.9 < np.sum(stamp) < 1.1
    assert stamp.shape[0] == stamp.shape[1] == 19
    stamp = render_stamp(0, 0, psf_model, 19)
    assert 0.9 < np.sum(stamp) < 1.1
    stamp = render_stamp(0, 0, psf_model, 1)
    assert np.sum(stamp) < 0.6
    assert stamp.shape[0] == stamp.shape[1] == 1


def test_get_jitter_params():
    res = _get_jitter_params({})
    assert res["jitter_major"] > 0
    assert res["jitter_minor"] > 0
    assert np.isfinite(res["jitter_position_angle"])
    meta = {"jitter_major": 4}
    res = _get_jitter_params(meta)
    assert res["jitter_major"] == meta["jitter_major"]


def rms(stamp, coord):
    mu = np.sum(coord * stamp) / np.sum(stamp)
    sigma = np.sqrt(np.sum((coord - mu) ** 2 * stamp) / np.sum(stamp))
    return sigma


def test_evaluate_gaussian_fft():
    param = dict(jitter_major=8, jitter_minor=8, jitter_position_angle=0)
    shape = (19, 19)
    fft = _evaluate_gaussian_fft(param, shape, 0.008)
    stamp = np.fft.fftshift(np.fft.irfft2(fft, s=shape))
    tolerance = 0.01
    assert np.abs(np.sum(stamp) - 1) < tolerance

    # check that the gaussian's have the right rms's
    xx, yy = np.meshgrid(np.arange(shape[1]), np.arange(shape[0]))
    assert np.abs(rms(stamp, xx) - 1) < tolerance
    assert np.abs(rms(stamp, yy) - 1) < tolerance

    fft = _evaluate_gaussian_fft(param, shape, 0.004)
    stamp = np.fft.fftshift(np.fft.irfft2(fft, s=shape))
    assert np.abs(rms(stamp, xx) - 2) < tolerance
    assert np.abs(rms(stamp, yy) - 2) < tolerance

    # check that the position angle uses the right conventions
    param["jitter_major"] = 24
    param["jitter_minor"] = 8
    fft = _evaluate_gaussian_fft(param, shape, 0.008)
    stamp = np.fft.fftshift(np.fft.irfft2(fft, s=shape))
    assert np.abs(rms(stamp, yy) - 3) < tolerance
    assert np.abs(rms(stamp, xx) - 1) < tolerance

    # make sure we tilt to the right when the position angle
    # is mildly positive
    param["jitter_position_angle"] = 30
    fft = _evaluate_gaussian_fft(param, shape, 0.008)
    stamp = np.fft.fftshift(np.fft.irfft2(fft, s=shape))
    tophalf = np.s_[shape[0] // 2, :]
    assert np.sum((xx * stamp)[tophalf]) / np.sum(stamp[tophalf]) > 0


def test_add_jitter(setup_inputs):
    img = setup_inputs["image"]
    psf_ref_model = setup_inputs["psf_ref_model_f087"]

    # at least check that it runs and that the results are different?
    # it would be nice to check that the stamp sizes change in the
    # expected ways...
    img = deepcopy(img)
    psf_ref_model = deepcopy(psf_ref_model)
    psf_ref_model.meta.jitter_major = 8
    psf_ref_model.meta.jitter_minor = 8
    psf_ref_model.meta.jitter_position_angle = 0
    img.meta.guide_star.jitter_major = 16
    img.meta.guide_star.jitter_minor = 16
    img.meta.guide_star.jitter_position_angle = 0

    newstamps = add_jitter(psf_ref_model, img)
    shape = psf_ref_model.psf.shape[-2:]
    npts = 5
    center = np.s_[
        shape[0] // 2 - npts : shape[0] // 2 + npts,
        shape[1] // 2 - npts : shape[1] // 2 + npts,
    ]
    idx = next(iter(np.ndindex(psf_ref_model.psf.shape[:-2])))
    xx, yy = np.meshgrid(np.arange(shape[1]), np.arange(shape[0]))
    assert rms(newstamps[idx][center], xx[center]) > rms(
        psf_ref_model.psf[idx][center], xx[center]
    )
    img.meta.guide_star.jitter_major = 0
    img.meta.guide_star.jitter_minor = 0
    newstamps = add_jitter(psf_ref_model, img)
    assert rms(newstamps[idx][center], xx[center]) < rms(
        psf_ref_model.psf[idx][center], xx[center]
    )


def test_azimuthally_average_via_fft(setup_inputs):
    psf_ref_model_f087 = setup_inputs["psf_ref_model_f087"]
    img = psf_ref_model_f087.psf[0, 0, 0].copy()
    img_avg = _azimuthally_average_via_fft(img, pixel_scale_ratio=0.5)
    img_cen = _central_stamp(img, size=3)
    img_avg_cen = _central_stamp(img_avg, size=3)
    oldstd = np.std(img_cen / img_cen[::-1, ::-1])
    newstd = np.std(img_avg_cen / img_avg_cen[::-1, ::-1])
    # in my tests oldstd is 0.09 and newstd is <1e-9.
    assert oldstd > 0.01
    assert newstd < 0.01

    grid_x, grid_y = np.mgrid[0:201, 0:201]
    gauss_model = Gaussian2D(1.0, 100, 100, 20, 20)
    gauss = gauss_model(grid_x, grid_y)
    smoothed = _azimuthally_average_via_fft(gauss)
    delta = gauss - smoothed

    assert np.mean(delta) < 1.0e-6
    assert mad_std(delta) < 1.0e-3


@pytest.mark.parametrize(
    "size",
    [40, 41],
)
def test_downsample_by_interpolation(size):
    pts = np.arange(size) - (size - 1) / 2
    xx, yy = np.meshgrid(pts, pts)
    gaussian = np.exp(-((xx / 5) ** 2) / 2 - (yy / 5) ** 2 / 2)

    gaussian_downsample = _downsample_by_interpolation(gaussian, downsample=4)
    assert gaussian_downsample.shape[0] < gaussian.shape[0] / 4 + 1

    def center(img):
        yy, xx = np.meshgrid(np.arange(img.shape[0]), np.arange(img.shape[1]))
        xcen = np.sum(xx * img) / np.sum(img)
        ycen = np.sum(yy * img) / np.sum(img)
        return xcen, ycen

    cen = center(gaussian)
    cen_downsample = center(gaussian_downsample)
    cenfrac = cen[0] - gaussian.shape[1] / 2
    cen_downsamplefrac = cen_downsample[0] - gaussian_downsample.shape[1] / 2
    # test that both of these images are centered the same way
    assert np.abs(cenfrac - cen_downsamplefrac) < 0.0001


def test_create_convolution_kernel(setup_inputs):
    mod_f087 = setup_inputs["psf_ref_model_f087"]
    mod_f184 = setup_inputs["psf_ref_model_f184"]
    stamp_f087 = _central_stamp(mod_f087.psf[0, 1, 0], 91)
    stamp_f184 = _central_stamp(mod_f184.psf[0, 1, 0], 91)
    conv_kernel = _create_convolution_kernel(stamp_f087, stamp_f184)
    sz = 19
    diff_noconv = np.sum(_central_stamp(stamp_f087 - stamp_f184, sz) ** 2)
    mod_f184_conv = convolve(stamp_f087, conv_kernel)
    diff_conv = np.sum(_central_stamp(mod_f184_conv - stamp_f184, sz) ** 2)
    print(diff_conv, diff_noconv, diff_conv / diff_noconv)
    # FIXME
    # in my tests diff_conv is 1e-5, diff_noconv is 0.008, and the ratio
    # is 1.5e-3
    assert diff_conv < diff_noconv / 100


def test_central_stamp():
    img = np.zeros((99, 99), dtype="f4")
    cen = _central_stamp(img, 19)
    assert cen.shape[0] == 19
    cen = _central_stamp(img, 20)
    assert cen.shape[0] == 21  # needed to make it bigger to be central
    img = np.zeros((40, 40), dtype="f4")
    cen = _central_stamp(img, 20)
    assert cen.shape[0] == 20
    cen = _central_stamp(img, 21)
    assert cen.shape[0] == 22  # needed to make it bigger to be central


def test_psf_model_type(setup_inputs):
    """ImageModel uses GriddedPSFModel; MosaicModel uses ImagePSF (L3 PSF)."""
    psf_ref_model = setup_inputs["psf_ref_model_f087"]
    center = np.array([[image_model_shape[0] / 2, image_model_shape[1] / 2]])

    # L2: ImageModel gets a GriddedPSFModel
    catalog = _PSFCatalog(setup_inputs["image"], psf_ref_model, center)
    assert isinstance(catalog.psf_model, GriddedPSFModel)

    # L3: MosaicModel gets an ImagePSF
    mosaic = MosaicModel.create_fake_data(shape=image_model_shape)
    mosaic.meta.resample.pixfrac = 1.0
    mosaic.meta.wcsinfo.pixel_scale = 1.5277777769528157e-05  # 0.055 arcsec
    mosaic.data = setup_inputs["image"].data
    mosaic.err = setup_inputs["image"].err
    catalog2 = _PSFCatalog(mosaic, psf_ref_model, center)
    assert isinstance(catalog2.psf_model, ImagePSF)


def _epsf_ref(nfocus, nspectral, size=17, oversample=4):
    """An ePSF reference whose slices are distinguishable by their values."""
    psf = np.ones((nfocus, nspectral, 1, size, size), dtype=np.float32)
    psf *= oversample**2 / size**2
    psf *= (1 + np.arange(nfocus * nspectral)).reshape(nfocus, nspectral, 1, 1, 1)
    meta = {
        "pixel_x": [2047.5],
        "pixel_y": [2047.5],
        "jitter_major": 0.0,
        "jitter_minor": 0.0,
        "jitter_position_angle": 0.0,
    }
    model = EpsfRefModel.create_minimal({"meta": meta, "psf": psf})
    model.meta["oversample"] = oversample
    return model


@pytest.mark.parametrize(
    "shape, kwargs, index",
    [
        ((3, 3), {}, (0, 1)),  # CRDS files default to in focus, G2V
        ((1, 1), {}, (0, 0)),  # empirical files have one ePSF
        ((3, 3), {"focus": 1, "spectral_type": 2}, (1, 2)),
    ],
)
def test_get_gridded_psf_model_slice(shape, kwargs, index):
    """The default spectral type depends on whether the reference file has multiple spectral types."""
    ref = _epsf_ref(*shape)
    model = get_gridded_psf_model(ref, **kwargs)
    np.testing.assert_allclose(model.data[0], ref.psf[index][0])


def test_get_gridded_psf_model_missing_slice():
    """An explicit spectral type that the file lacks is an error."""
    with pytest.raises(IndexError):
        get_gridded_psf_model(_epsf_ref(1, 1), spectral_type=1)


@pytest.mark.parametrize("match_jitter", [True, False])
def test_open_psf_model_match_jitter(setup_inputs, match_jitter, tmp_path):
    """match_jitter=False leaves the reference PSF unchanged."""
    img = deepcopy(setup_inputs["image"])
    psf_ref_model = setup_inputs["psf_ref_model_f087"]
    img.meta.guide_star.jitter_major = 16
    img.meta.guide_star.jitter_minor = 16
    img.meta.guide_star.jitter_position_angle = 0
    ref_path = tmp_path / "epsf.asdf"
    psf_ref_model.save(ref_path)

    with open_psf_model(ref_path, img, match_jitter=match_jitter) as psf_model:
        same = np.allclose(psf_model.psf, psf_ref_model.psf)
    assert same != match_jitter
