"""Project-wide pytest options."""


def pytest_addoption(parser):
    parser.addoption(
        "--bigdata", action="store_true", help="use big data sets (intranet)"
    )
    parser.addoption("--env", default="dev", help="specify what environment to test")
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
