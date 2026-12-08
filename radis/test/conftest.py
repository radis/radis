# -*- coding: utf-8 -*-
"""Shared pytest fixtures for the radis test suite."""

import pytest


@pytest.fixture
def legacy_sparse_waverange():
    """Run the test with SPARSE_WAVERANGE='simple'.

    For tests that predate multi_sparse_grid and use parameters incompatible
    with it (neighbour_lines > 0, optimization='simple', ...): with
    multi_sparse_grid those raise a ValueError by design.
    """
    import radis

    init = radis.config["SPARSE_WAVERANGE"]
    radis.config["SPARSE_WAVERANGE"] = "simple"
    yield
    radis.config["SPARSE_WAVERANGE"] = init


@pytest.fixture
def no_sparse_waverange():
    """Run the test with SPARSE_WAVERANGE=False.

    For tests using features not implemented with any sparse grid
    (e.g. broadening_method='fft' with multi_sparse_grid, pseudo-continuum,
    eq_bands/non_eq_bands with multi_sparse_grid).
    """
    import radis

    init = radis.config["SPARSE_WAVERANGE"]
    radis.config["SPARSE_WAVERANGE"] = False
    yield
    radis.config["SPARSE_WAVERANGE"] = init
