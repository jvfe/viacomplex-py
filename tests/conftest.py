"""Suite-wide options: the opt-in live v1.0 oracle (see tests/reference.py)."""

from __future__ import annotations

import os

from . import reference


def pytest_addoption(parser):
    parser.addoption("--oracle-dir", default=os.environ.get(reference.ORACLE_ENV),
                     help="folder with v1.0's binaries (bin/ViaComplex_cl_linux/) and the "
                          f"instrumented build (instrumented/); also ${reference.ORACLE_ENV}. "
                          "Without it, tests that run v1.0 live are deselected.")


def pytest_configure(config):
    config.addinivalue_line("markers", "oracle: runs the live v1.0 oracle (needs --oracle-dir)")
    reference.set_oracle_dir(config.getoption("--oracle-dir"))


def pytest_collection_modifyitems(config, items):
    import pytest
    for item in items:
        if reference.ORACLE_FIXTURES & set(getattr(item, "fixturenames", ())):
            item.add_marker(pytest.mark.oracle)
    if config.getoption("--oracle-dir"):
        return
    keep, drop = [], []
    for item in items:
        (drop if item.get_closest_marker("oracle") else keep).append(item)
    if drop:
        config.hook.pytest_deselected(items=drop)
        items[:] = keep
        config._viacomplex_oracle_deselected = len(drop)


def pytest_terminal_summary(terminalreporter, exitstatus, config):
    n = getattr(config, "_viacomplex_oracle_deselected", 0)
    if n:
        terminalreporter.write_line(
            f"{n} tests that run the live v1.0 oracle were not run (pass --oracle-dir=PATH or set "
            f"{reference.ORACLE_ENV}); the recorded v1.0 references were all checked.")
