import shutil

import pytest

pytest_plugins = ["pytester"]


@pytest.mark.parametrize("testpath", [None, "docs", "romancal"])
@pytest.mark.parametrize("override", [False, True])
def test_project_options(pytester, pytestconfig, testpath, override):
    root = pytestconfig.rootpath
    shutil.copy(root / "pyproject.toml", pytester.path)
    shutil.copy(root / "conftest.py", pytester.path)
    for dirname in ("docs", "romancal"):
        testdir = pytester.path / dirname
        testdir.mkdir()
        (testdir / f"test_{dirname}_options.py").write_text(
            """
def test_options(request):
    config = request.config
    override = config.getoption("--bigdata")
    assert config.getoption("--env") == ("stable" if override else "dev")
    assert config.getini("inputs_root") == ("custom-input" if override else "roman-pipeline")
    assert config.getini("results_root") == (
        "custom-output" if override else "roman-pipeline-results/regression-tests/runs/"
    )
"""
        )

    args = []
    if testpath:
        args.append(testpath)
    if override:
        args.extend(
            [
                "--bigdata",
                "--env=stable",
                "-o",
                "inputs_root=custom-input",
                "-o",
                "results_root=custom-output",
            ]
        )
    result = pytester.runpytest_subprocess(*args)
    result.assert_outcomes(passed=1 if testpath else 2)
