# -*- coding: utf-8 -*-
"""
Test air dispersion functions
"""

import numpy as np
import pytest

from radis.phys.air import air2vacuum, air_index_dispersion, vacuum2air


@pytest.mark.fast
@pytest.mark.parametrize(
    "scalar", [0.132, np.float64(0.132), np.float32(0.132), np.array(0.132)]
)
def test_air_index_dispersion_below_300nm_scalar(scalar):
    with pytest.warns(UserWarning, match="below its lower limit of validity: 300 nm"):
        assert air_index_dispersion(scalar) == 1


@pytest.mark.fast
@pytest.mark.parametrize("wl", [132.0, np.float64(132.0), np.float32(132.0)])
def test_vacuum2air_and_air2vacuum_below_300nm_scalar(wl):
    with pytest.warns(UserWarning, match="below its lower limit of validity: 300 nm"):
        assert vacuum2air(wl) == wl
    with pytest.warns(UserWarning, match="below its lower limit of validity: 300 nm"):
        assert air2vacuum(wl) == wl


@pytest.mark.fast
def test_air_index_dispersion_below_300nm_array():
    arr = np.array([0.132, 0.5])
    with pytest.warns(UserWarning, match="below its lower limit of validity: 300 nm"):
        res = air_index_dispersion(arr)
    assert res[0] == 1.0
    assert np.isclose(res[1], air_index_dispersion(0.5))

    arr_2d = np.array([[0.132, 0.5], [0.25, 0.6]])
    with pytest.warns(UserWarning, match="below its lower limit of validity: 300 nm"):
        res_2d = air_index_dispersion(arr_2d)
    assert res_2d[0, 0] == 1.0
    assert res_2d[1, 0] == 1.0
    assert np.isclose(res_2d[0, 1], air_index_dispersion(0.5))
