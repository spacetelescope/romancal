"""Project default for pytest"""

from __future__ import annotations

import inspect
import json
import logging
import sys
from contextlib import chdir
from io import StringIO
from typing import TYPE_CHECKING

import pytest
from astropy import coordinates as coord
from astropy import units as u
from astropy.modeling.models import Shift
from astropy.time import Time
from gwcs import coordinate_frames as cf
from gwcs import wcs
from roman_datamodels import datamodels as rdm
from stpipe.crds_client import get_context_used

from romancal._pytest.resource_tracker import ResourceTracker
from romancal.assign_wcs.assign_wcs import add_s_region, v23tosky

if TYPE_CHECKING:
    from collections.abc import Generator
    from pathlib import Path

collect_ignore = ["lib/dqflags.py"]


@pytest.fixture(scope="session")
def dms_logger():
    """Set up a 'DMS' logger for use in tests.

    The primary use is to report DMS requirement log
    messages to stderr but can also be used for general
    stderr logging in tests.
    """
    logger = logging.getLogger("DMS")
    # Don't propagate to root logger to avoid double reporting
    # during stpipe API calls (like Step.call).
    logger.propagate = False
    handler = logging.StreamHandler(sys.stdout)
    handler.setFormatter(
        logging.Formatter("%(asctime)s - %(name)s - %(levelname)s - %(message)s")
    )
    logger.addHandler(handler)
    logger.setLevel(logging.INFO)
    return logger


@pytest.fixture(scope="function")
def function_jail(tmp_path) -> Generator[Path, None, None]:
    """Perform test in a pristine temporary working directory."""
    with chdir(tmp_path):
        yield tmp_path


@pytest.fixture(scope="module")
def module_jail(request, tmp_path_factory):
    """Run test in a pristine temporary working directory, scoped to module.

    This fixture is the same as function_jail, but scoped to module
    instead of function.  This allows a fixture using it to produce files in a
    temporary directory, and then have the tests access them.
    """
    path = request.module.__name__.split(".")[-1]
    if request._parent_request.fixturename is not None:
        path = path + "_" + request._parent_request.fixturename
    newpath = tmp_path_factory.mktemp(path)

    with chdir(newpath):
        yield newpath


@pytest.hookimpl(trylast=True)
def pytest_configure(config):
    terminal_reporter = config.pluginmanager.getplugin("terminalreporter")
    config.pluginmanager.register(
        TestDescriptionPlugin(terminal_reporter), "testdescription"
    )


def pytest_report_header(config):
    """
    Add CRDS_CONTEXT to pytest report header.

    Parameters
    ----------
    config : pytest.config.Config
        Pytest configuration object.

    Returns
    -------
    str
        Report header string with CRDS context information.
    """

    return f"crds_context: {get_context_used('roman')}"


class TestDescriptionPlugin:
    """Pytest plugin to print the test docstring when `pytest -vv` is used.

    This plug-in was added to support JWST instrument team testing and
    reporting for the JWST calibration pipeline.
    """

    def __init__(self, terminal_reporter):
        self.terminal_reporter = terminal_reporter
        self.desc = None

    def pytest_runtest_protocol(self, item):
        try:
            # Get the docstring for the test
            self.desc = inspect.getdoc(item.obj)
        except AttributeError:
            self.desc = None

    @pytest.hookimpl(hookwrapper=True, tryfirst=True)
    def pytest_runtest_logstart(self, nodeid, location):
        # When run as `pytest` or `pytest -v`, no change in behavior
        if self.terminal_reporter.verbosity <= 1:
            yield
        # When run as `pytest -vv`, `pytest -vvv`, etc, print the test docstring
        else:
            self.terminal_reporter.write("\n")
            yield
            if self.desc:
                self.terminal_reporter.write(f"\n{self.desc} ")


@pytest.fixture(scope="function")
def create_mock_asn_file():
    def _create_asn_file(
        tmp_path: str | None, members_mapping: dict | None = None
    ) -> str:
        """
        Create a mock association file with the provided members mapping.

        Parameters
        ----------
        tmp_path : str or None
            Path to the temporary directory to store the association file.
            If None return association dictionary.
        members_mapping : list, optional
            Mapping of members to include in the association file (default: None).

        Returns
        -------
        str
            Path to the created association file.
        """
        asn_content = """
            {
                "asn_type": "None",
                "asn_rule": "DMS_ELPP_Base",
                "version_id": null,
                "code_version": "0.9.1.dev28+ge987cc9.d20230106",
                "degraded_status": "No known degraded exposures in association.",
                "program": "noprogram",
                "constraints": "No constraints",
                "asn_id": "a3001",
                "target": "none",
                "asn_pool": "test_pool_name",
                "products": [
                    {
                        "name": "files.asdf",
                        "members": [
                            {
                                "expname": "img_1.asdf",
                                "exptype": "science"
                            },
                            {
                                "expname": "img_2.asdf",
                                "exptype": "science"
                            }
                        ]
                    }
                ]
            }
        """
        if members_mapping:
            asn_dict = json.loads(asn_content)
            asn_dict["products"][0]["members"] = []
            for x in members_mapping:
                asn_dict["products"][0]["members"].append(x)
            asn_content = json.dumps(asn_dict)

        if tmp_path is None:
            return json.loads(asn_content)

        asn_file_path = str(tmp_path / "sample_asn.json")
        asn_file = StringIO()
        asn_file.write(asn_content)
        with open(asn_file_path, mode="w") as f:
            print(asn_file.getvalue(), file=f)

        return asn_file_path

    return _create_asn_file


def _create_wcs(input_dm, shift_1=0, shift_2=0):
    """
    Create a basic WCS object (with optional shift) and
    append it to the input_dm.meta attribute.

    The WCS object will have a pipeline with the required
    steps to validate against the TweakReg pipeline.

    Parameters
    ----------
    input_dm : roman_datamodels.ImageModel
        A Roman image datamodel.
    shift_1 : int, optional
        Shift to be applied in the direction of the first axis, by default 0
    shift_2 : int, optional
        Shift to be applied in the direction of the second axis, by default 0
    """

    shape = input_dm.data.shape

    # create necessary transformations
    distortion = Shift(-shift_1) & Shift(-shift_2)
    tel2sky = v23tosky(input_dm)

    # create required frames
    detector = cf.Frame2D(name="detector", axes_order=(0, 1), unit=(u.pix, u.pix))
    v2v3 = cf.Frame2D(
        name="v2v3",
        axes_order=(0, 1),
        axes_names=("v2", "v3"),
        unit=(u.arcsec, u.arcsec),
    )
    world = cf.CelestialFrame(reference_frame=coord.ICRS(), name="world")

    # create pipeline
    pipeline = [
        wcs.Step(detector, distortion),
        wcs.Step(v2v3, tel2sky),
        wcs.Step(world, None),
    ]

    wcs_obj = wcs.WCS(pipeline)
    wcs_obj.bounding_box = ((-0.5, shape[-2] + 0.5), (-0.5, shape[-1] + 0.5))

    input_dm.meta["wcs"] = wcs_obj

    add_s_region(input_dm)


def _base_image(shift_1=0, shift_2=0):
    l2 = rdm.ImageModel.create_fake_data(shape=(100, 100))
    l2.meta.exposure.start_time = Time(
        "2024-01-03T00:00:00.0", format="isot", scale="utc"
    )
    l2.meta.filename = "none"
    l2.meta.cal_logs = []
    l2.meta.cal_step = {}
    for step_name in l2.schema_info("required")["roman"]["meta"]["cal_step"][
        "required"
    ].info:
        l2.meta.cal_step[step_name] = "INCOMPLETE"
    l2.meta.background = {"level": -999999.0, "method": "None", "subtracted": False}
    l2.var_flat = l2.var_poisson.copy()
    _create_wcs(l2)
    l2.meta.wcsinfo.vparity = -1
    return l2


@pytest.fixture
def base_image():
    """
    Create a base image with a realistic WCSInfo and a WCS.

    Notes
    -----
    The size of the image needs to be relatively large in order for
    the source catalog step to find a reasonable number of sources in the image.

    shift_1 and shift_2 (units in pixel) are used to shift the WCS projection plane.
    """

    return _base_image


@pytest.fixture
def ignore_metadata_paths():
    """
    List of metadata paths that will contain always variable values.

    These include versions, dates, logs, etc. that will often differ.
    """
    return [
        "asdf_library",
        "history",
        "roman.meta.ref_file.crds.version",
        "roman.meta.ref_file.crds.context",
        "roman.meta.calibration_software_version",
        "roman.cal_logs",
        "roman.meta.cal_logs",
        "roman.meta.date",
        "roman.meta.file_date",
        # No longer written, but still present in the regression test truth files.
        # Remove this entry once those files have been regenerated; see
        # https://github.com/spacetelescope/romancal/issues/2646
        "roman.individual_image_cal_logs",
        "roman.meta.individual_image_meta",
    ]


@pytest.fixture
def ignore_parquet_metadata_paths(ignore_metadata_paths):
    """
    List of parquet metadata paths to ignore during testings.
    """
    return [
        *ignore_metadata_paths,
        "table_meta_yaml",
        "source_catalog",
        "roman.meta.filename",
        "roman.meta.model_type",
        "roman.meta.ref_file",
        "roman.meta.image",
        "roman.meta.forced_segmentation",
    ]


def pytest_addoption(parser):
    """Register test options used by unit and regression tests.

    ``ci_watson`` may already register ``--bigdata`` / ``--env`` when that
    package is installed, so those options are added only if missing.
    ``inputs_root`` / ``results_root`` must be registered here so
    ``pyproject.toml`` values are valid under ``--strict-config`` even when
    ``ci_watson`` is not installed (as in this project's CI test extra).
    """
    try:
        parser.addoption(
            "--bigdata", action="store_true", help="use big data sets (intranet)"
        )
    except ValueError:
        pass

    try:
        parser.addoption(
            "--env", default="dev", help="specify what environment to test"
        )
    except ValueError:
        pass

    parser.addini(
        "inputs_root",
        "Root dir (or data repository name) for test input files.",
        default=None,
    )
    parser.addini(
        "results_root",
        "Root dir (or data repository name) for test result/output files.",
        default=None,
    )


def pytest_runtest_setup(item):
    if "bigdata" in item.keywords and not item.config.getvalue("bigdata"):
        pytest.skip("need --bigdata option to run")


@pytest.fixture(scope="module")
def resource_tracker():
    """Fixture to return the current module-scoped ResourceTracker.

    Use by calling ``track`` to generate a context in which resource
    usage will be tracked.

    .. code-block:: python

        with resource_tracker.track():
            # do stuff

    For resources used during tests providing a function-scoped
    request fixture result as the log argument will also log the
    used resources to the junit results.xml.

    .. code-block:: python

        def test_something(resource_tracker, request):
            with resource_tracker.track(log=request):
                # do stuff

    For resources used during fixtures the tracked resources
    can be logged in a separate test using ``log_tracked_resources``.
    """
    return ResourceTracker()


@pytest.fixture()
def log_tracked_resources(resource_tracker, request):
    """Fixture to log resources tracked by ``resource_tracker``.

    .. code-block:: python

        @pytest.fixture
        def my_fixture(resource_tracker):
            with resource_tracker.track():
                # do stuff

        def test_write_log(log_tracked_resources, my_fixture):
            log_tracked_resources()
    """

    def callback():
        resource_tracker.log(request)

    yield callback
