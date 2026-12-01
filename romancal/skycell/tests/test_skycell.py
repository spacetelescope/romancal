"""Unit tests for skycell functions"""

import warnings
from pathlib import Path

import numpy as np
import pytest
import roman_datamodels
import spherical_geometry.polygon as sgp
from astropy.coordinates import SkyCoord
from numpy.testing import assert_allclose, assert_array_equal

from romancal.associations import skycell_asn
from romancal.skycell import skymap

DATA_DIRECTORY = Path(__file__).parent / "data"

SAMPLE_SKYCELL_NAMES = [
    "000p86x66y30",
    "000p86x35y50",
    "000p86x62y59",
    # north pole
    "135p90x51y25",
    "135p90x49y30",
    "135p90x38y33",
    "135p90x67y39",
    "135p90x35y43",
    "135p90x59y48",
    "135p90x41y52",
    "135p90x65y57",
    "135p90x33y61",
    "135p90x62y67",
]


def assert_corners_on_pixel_corners(
    wcsobj, radec_corners: np.ndarray, pixel_shape: tuple[int, int]
):
    """the stored corners of a skycell lie on the corners of its pixel grid,
    in the order (0, 0), (nx, 0), (nx, ny), (0, ny)"""
    pixels = np.array(wcsobj.invert(*radec_corners.T, with_bounding_box=False)).T
    nx, ny = pixel_shape
    expected = [(-0.5, -0.5), (nx - 0.5, -0.5), (nx - 0.5, ny - 0.5), (-0.5, ny - 0.5)]
    assert_allclose(pixels, expected, atol=1e-4)


def sky_handedness(wcsobj, x: float, y: float, delta: float = 1.0) -> float:
    """determinant of d(east, north)/d(x, y), positive for a mirror image

    Local, so it is meaningful for skycells near a pole, where right ascension
    along a pixel row is not monotonic.
    """
    ra, dec = wcsobj(x, y, with_bounding_box=False)
    cos_dec = np.cos(np.deg2rad(dec))

    def offset(dx: float, dy: float) -> tuple[float, float]:
        ra_offset, dec_offset = wcsobj(x + dx, y + dy, with_bounding_box=False)
        east = (((ra_offset - ra + 180) % 360) - 180) * cos_dec
        return east, dec_offset - dec

    (east_x, north_x), (east_y, north_y) = offset(delta, 0), offset(0, delta)
    return east_x * north_y - east_y * north_x


@pytest.fixture(scope="module")
def skymap_subset() -> skymap.SkyMap:
    """
    smaller subset to allow these tests
    to run without access to the full skymap from CRDS.
    """
    with skymap.SkyMap(DATA_DIRECTORY / "skymap_subset.asdf") as skymap_subset:
        yield skymap_subset


@pytest.fixture(scope="module")
def old_parity_skymap_subset(tmp_path_factory) -> skymap.SkyMap:
    """
    stand-in for an old skymap in the mirror-image handedness, which has no
    `meta.vparity`: the subset with each skycell's pixel grid mirrored in x
    """
    path = tmp_path_factory.mktemp("skymap") / "skymap_subset_old_parity.asdf"
    with roman_datamodels.open(DATA_DIRECTORY / "skymap_subset.asdf") as model:
        skycells = np.array(model.skycells)
        skycells["x_tangent"] = model.meta.nxy_skycell - 1 - skycells["x_tangent"]
        # keep the corners in pixel order: (0, 0), (nx, 0), (nx, ny), (0, ny)
        for a, b in ((1, 2), (3, 4)):
            for coord in ("ra", "dec"):
                skycells[[f"{coord}_corn{a}", f"{coord}_corn{b}"]] = skycells[
                    [f"{coord}_corn{b}", f"{coord}_corn{a}"]
                ].copy()
        model.skycells = skycells
        del model.meta["vparity"]
        model.save(path)

    old_parity = skymap.SkyMap(path)
    yield old_parity
    old_parity.model.close()


@pytest.fixture(params=["delivered", "old_parity"])
def either_skymap_subset(
    request, skymap_subset, old_parity_skymap_subset
) -> skymap.SkyMap:
    """both handedness conventions"""
    return {
        "delivered": skymap_subset,
        "old_parity": old_parity_skymap_subset,
    }[request.param]


@pytest.fixture()
def sample_skycells(skymap_subset) -> skymap.SkyCells:
    return skymap.SkyCells.from_names(SAMPLE_SKYCELL_NAMES, skymap=skymap_subset)


def test_skycell_from_name(skymap_subset):
    skycell = skymap.SkyCells.from_names(["135p90x43y50"], skymap=skymap_subset)

    assert skycell == skymap.SkyCells([646], skymap=skymap_subset)

    assert skycell.data == np.void(
        (
            "135p90x43y50",
            224.99999999999997,
            89.48668040110688,
            -90.0,
            36099.5,
            2499.5,
            221.0384731174898,
            89.44716843824965,
            220.4041123081352,
            89.52333943360831,
            229.59588769186476,
            89.52333943360831,
            228.96152688251019,
            89.44716843824965,
        ),
        dtype=[
            ("name", "<U16"),
            ("ra_center", "<f8"),
            ("dec_center", "<f8"),
            ("orientat", "<f4"),
            ("x_tangent", "<f8"),
            ("y_tangent", "<f8"),
            ("ra_corn1", "<f8"),
            ("dec_corn1", "<f8"),
            ("ra_corn2", "<f8"),
            ("dec_corn2", "<f8"),
            ("ra_corn3", "<f8"),
            ("dec_corn3", "<f8"),
            ("ra_corn4", "<f8"),
            ("dec_corn4", "<f8"),
        ],
    )

    with pytest.raises(KeyError):
        skymap.SkyCells.from_names(["r274dp63x63y81"], skymap=skymap_subset)

    with pytest.raises(KeyError):
        skymap.SkyCells.from_names(["notaskycellname"], skymap=skymap_subset)


def test_skycells_from_names_matches_full_search(skymap_subset):
    all_names = skymap_subset.model.skycells["name"]

    # skycells from several projection regions, in unsorted order
    indices = np.array([len(all_names) - 1, 999, 0, 2500, 1000])
    names = [str(name) for name in all_names[indices]]

    skycells = skymap.SkyCells.from_names(names, skymap=skymap_subset)

    assert_array_equal(skycells.indices, np.isin(all_names, names).nonzero()[0])
    assert_array_equal(skycells.indices, np.sort(indices))

    # A valid projection region with a skycell position that does not exist
    with pytest.raises(KeyError):
        skymap.SkyCells.from_names([names[0], "135p90x99y99"], skymap=skymap_subset)


@pytest.mark.filterwarnings("ignore:SkyCells.from_asns is deprecated")
def test_skycell_from_asn(skymap_subset, tmp_path):
    name = "000p86x38y69"
    wcs_info = skymap.SkyCells.from_names([name], skymap=skymap_subset).wcs_infos[0]
    asn = skycell_asn._create_metadata(
        ["r0000101001001001001_0001_wfi01_f158_cal.asdf"],
        "p",
        f"r00001_p_v01001001001001_{name}_f158",
        name,
        wcs_info,
        "0000101001001001001",
    )
    asn_path = tmp_path / "L3_mosaic_asn.json"
    asn_path.write_text(asn.dump()[1])

    with pytest.warns(DeprecationWarning, match="from_asns is deprecated"):
        skycell = skymap.SkyCells.from_asns([asn_path], skymap=skymap_subset)
    assert skycell.names == [name]

    # an association without skycell information
    with pytest.raises(ValueError, match="cannot extract skycell information"):
        skymap.SkyCells.from_asns(
            [{"skycell_wcs_info": "none", "target": "none"}], skymap=skymap_subset
        )


def test_skycell_from_projregion(skymap_subset):
    projregion = skymap.ProjectionRegion(0, skymap=skymap_subset)

    assert skymap.SkyCells(
        projregion.skycell_indices[100], skymap=skymap_subset
    ) == skymap.SkyCells.from_names(["135p90x30y44"], skymap=skymap_subset)

    assert (
        projregion.skycell_indices[-1]
        != skymap.ProjectionRegion(1, skymap=skymap_subset).skycell_indices[0]
    )


def test_projregion_from_skycell(skymap_subset):
    skycell = skymap.SkyCells.from_names(["135p90x43y50"], skymap=skymap_subset)

    projregion0 = skymap.ProjectionRegion(0, skymap=skymap_subset)
    projregion1 = skymap.ProjectionRegion(1, skymap=skymap_subset)

    assert len(skycell.projection_regions) == 1
    # source catalogs pack this into 64-bit source ids
    assert skycell.projection_regions.dtype == np.int64
    assert skycell.projection_regions[0] == projregion0.index  # this calls CRDS!

    assert (
        skymap.ProjectionRegion.from_skycell_index(107, skymap=skymap_subset)
        == projregion0
    )

    assert (
        skymap.ProjectionRegion.from_skycell_index(0, skymap=skymap_subset)
        == projregion0
    )

    assert (
        skymap.ProjectionRegion.from_skycell_index(
            projregion0.data["skycell_end"], skymap=skymap_subset
        )
        == projregion1
    )

    with pytest.raises(KeyError):
        skymap.ProjectionRegion.from_skycell_index(-1, skymap=skymap_subset)

    with pytest.raises(KeyError):
        skymap.ProjectionRegion.from_skycell_index(10000, skymap=skymap_subset)


def test_projregion_wcs_shape(skymap_subset):
    # region 1 is not square, so a transposed shape would show up here
    projregion = skymap.ProjectionRegion(1, skymap=skymap_subset)
    nx, ny = projregion.pixel_shape
    assert nx != ny

    assert projregion.wcs.array_shape == (ny, nx)
    assert projregion.wcs.bounding_box.bounding_box(order="F") == (
        (-0.5, nx - 0.5),
        (-0.5, ny - 0.5),
    )


@pytest.mark.parametrize("name", SAMPLE_SKYCELL_NAMES)
def test_skycell_wcs_pixel_to_world(name, either_skymap_subset):
    skycell = skymap.SkyCells.from_names([name], skymap=either_skymap_subset)

    wcsobj = skycell.wcs[0]

    # forward transform of the pixel corners gives the stored corners
    nx, ny = skycell.pixel_shape
    corners = SkyCoord(
        *wcsobj(
            [-0.5, nx - 0.5, nx - 0.5, -0.5],
            [-0.5, -0.5, ny - 0.5, ny - 0.5],
            with_bounding_box=False,
        ),
        unit="deg",
    )
    stored = SkyCoord(*skycell.radec_corners[0].T, unit="deg")
    assert_allclose(stored.separation(corners).to("mas").value, 0, atol=1)


@pytest.mark.parametrize("name", SAMPLE_SKYCELL_NAMES)
def test_skycell_wcs_world_to_pixel(name, either_skymap_subset):
    skycell = skymap.SkyCells.from_names([name], skymap=either_skymap_subset)

    assert_corners_on_pixel_corners(
        skycell.wcs[0], skycell.radec_corners[0], skycell.pixel_shape
    )


@pytest.mark.parametrize("name", SAMPLE_SKYCELL_NAMES)
def test_skycell_wcsinfo(name, either_skymap_subset):
    skycell = skymap.SkyCells.from_names([name], skymap=either_skymap_subset)

    wcsobj = skycell.wcs[0]
    wcs_info = skycell.wcs_infos[0]

    assert_allclose(
        wcsobj(
            (wcs_info["nx"] / 2.0) - 0.5,
            (wcs_info["ny"] / 2.0) - 0.5,
        ),
        (wcs_info["ra_center"], wcs_info["dec_center"]),
        rtol=1e-7,
    )

    # right ascension increases to the left for vparity = -1
    center = ((wcs_info["nx"] - 1) / 2, (wcs_info["ny"] - 1) / 2)
    assert np.sign(sky_handedness(wcsobj, *center)) == wcs_info["vparity"]


def test_skymap_vparity(skymap_subset, old_parity_skymap_subset):
    """the handedness of a skymap comes from `meta.vparity`, defaulting to +1"""

    # fresh instances, since vparity is cached
    with pytest.warns(UserWarning, match="mirror-image parity"):
        assert skymap.SkyMap(old_parity_skymap_subset.path).vparity == 1
    with warnings.catch_warnings():
        warnings.simplefilter("error", UserWarning)
        assert skymap.SkyMap(skymap_subset.path).vparity == -1

    # and is recorded in the wcs info written to associations
    name = SAMPLE_SKYCELL_NAMES[0]
    for sm in (skymap_subset, old_parity_skymap_subset):
        skycell = skymap.SkyCells.from_names([name], skymap=sm)
        assert skycell.wcs_infos[0]["vparity"] == sm.vparity
        assert skycell.wcs_infos[0]["skycells_ref_file"] == Path(sm.path).name
        projregion = skymap.ProjectionRegion(0, skymap=sm)
        assert projregion.wcs_info["vparity"] == sm.vparity
        assert projregion.wcs_info["skycells_ref_file"] == Path(sm.path).name


def test_skycells(skymap_subset):
    skycells = skymap.SkyCells.from_names(SAMPLE_SKYCELL_NAMES, skymap=skymap_subset)

    assert sorted(skycells.names) == sorted(SAMPLE_SKYCELL_NAMES)

    assert skycells.radec_corners.shape == (len(SAMPLE_SKYCELL_NAMES), 4, 2)
    assert skycells.vectorpoint_corners.shape == (len(SAMPLE_SKYCELL_NAMES), 4, 3)

    assert skycells.radec_centers.shape == (len(SAMPLE_SKYCELL_NAMES), 2)
    assert skycells.vectorpoint_centers.shape == (len(SAMPLE_SKYCELL_NAMES), 3)

    assert len(skycells.polygons) == len(SAMPLE_SKYCELL_NAMES)


def test_skycells_containing_centers(sample_skycells):
    # each skycell contains its own center, and perhaps other centers too
    containing = sample_skycells.containing(sample_skycells.radec_centers)
    assert sorted(containing) == sorted(sample_skycells.indices.tolist())
    for position, index in enumerate(sample_skycells.indices.tolist()):
        assert position in containing[index]


def test_skycells_containing(skymap_subset):
    skycells = skymap_subset.skycells
    rng = np.random.default_rng(3)
    # random points around projection regions 0 and 1
    radec = np.stack(
        [rng.uniform(-25, 25, 200) % 360, rng.uniform(84.4, 90, 200)], axis=1
    )

    containing = skycells.containing(radec)

    polygons = [
        sgp.SingleSphericalPolygon(corners, center)
        for corners, center in zip(
            skycells.vectorpoint_corners, skycells.vectorpoint_centers, strict=True
        )
    ]
    for point, (ra, dec) in enumerate(radec):
        found = {index for index, points in containing.items() if point in points}
        # a skycell that contains the point has its center within 0.055 degrees
        separations = skymap._separation(
            skycells.vectorpoint_centers, skymap._vectorpoints(np.array([ra, dec]))
        )
        nearby = np.flatnonzero(separations < 0.06)
        expected = {
            int(index) for index in nearby if polygons[index].contains_lonlat(ra, dec)
        }
        assert found == expected


@pytest.mark.parametrize(
    "radec,expected",
    [
        (
            [68.5, 3.0],
            {},
        ),
        (
            [17.00495323, 86.23671728],
            {2260: [0]},
        ),
    ],
)
def test_skycells_cores_containing(radec, expected, sample_skycells):
    assert sample_skycells.cores_containing(radec) == expected


def test_skycells_cores_containing_pole(skymap_subset):
    """the pole belongs to the skycell centered on it"""
    pole_skycell = skymap.SkyCells.from_names(["135p90x50y50"], skymap=skymap_subset)
    for ra in (0.0, 123.0):
        assert skymap_subset.skycells.cores_containing([ra, 90.0]) == {
            int(pole_skycell.indices[0]): [0]
        }


def test_skymap_close():
    skymap_subset = skymap.SkyMap(DATA_DIRECTORY / "skymap_subset.asdf")
    # Closing a sky map that was never opened does nothing.
    skymap_subset.close()

    model = skymap_subset.model
    skymap_subset.close()
    assert model._asdf._closed

    # The file is reopened on the next access.
    assert skymap_subset.model is not model
    assert len(skymap_subset.model.skycells) == len(skymap_subset.skycells)
    skymap_subset.close()


def test_skymap_context_manager():
    with skymap.SkyMap(DATA_DIRECTORY / "skymap_subset.asdf") as skymap_subset:
        model = skymap_subset.model
        assert not model._asdf._closed
    assert model._asdf._closed


def test_skymap_path_setter_closes_file():
    path = DATA_DIRECTORY / "skymap_subset.asdf"
    skymap_subset = skymap.SkyMap(path)
    model = skymap_subset.model
    skymap_subset.path = path
    assert model._asdf._closed
    skymap_subset.close()


def test_ra_in_range():
    # the upper bound is exclusive, so adjacent ranges share no points
    ra = np.array([337.5, 0.0, 22.5])
    assert skymap._ra_in_range(ra, 337.5, 22.5).tolist() == [True, True, False]
    assert skymap._ra_in_range(ra, 22.5, 67.5).tolist() == [False, False, True]
    # the full circle contains everything, including values that wrap to 360
    assert np.all(skymap._ra_in_range(np.array([0.0, 360.0, -1e-20]), 0.0, 360.0))
