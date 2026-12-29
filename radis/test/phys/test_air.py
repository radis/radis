# -*- coding: utf-8 -*-
"""
Test air index dispersion and vacuum/air wavelength conversions
"""

import warnings

import numpy as np
import pytest

from radis.phys.air import air2vacuum, vacuum2air


@pytest.mark.fast
@pytest.mark.parametrize("func", [vacuum2air, air2vacuum])
@pytest.mark.parametrize("cast", [np.float64, np.float32, np.array])
def test_air_index_below_300nm_numpy_scalar(func, cast):
    """Below 300 nm the air index is set to 1: NumPy scalars must give the
    same result as Python floats (132 nm is close to a pole of the Ciddor
    formula, see #158)."""

    with pytest.warns(UserWarning, match="lower limit of validity"):
        expected = func(132.0)
    with pytest.warns(UserWarning, match="lower limit of validity"):
        result = func(cast(132.0))

    assert expected == 132.0
    assert np.isclose(result, expected)


@pytest.mark.fast
@pytest.mark.parametrize("func", [vacuum2air, air2vacuum])
def test_air_index_2d_array(func):
    wl = np.array([[132.0, 500.0], [250.0, 600.0]])
    with pytest.warns(UserWarning, match="lower limit of validity"):
        res = func(wl)
    assert res[0, 0] == 132.0
    assert res[1, 0] == 250.0
    assert np.isclose(res[0, 1], func(500.0))
    assert np.isclose(res[1, 1], func(600.0))


@pytest.mark.fast
@pytest.mark.parametrize("func", [vacuum2air, air2vacuum])
@pytest.mark.parametrize(
    "wl", [500.0, np.float64(500.0), np.float32(500.0), np.array(500.0)]
)
def test_no_warning_in_valid_range(func, wl):
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert np.isclose(func(wl), func(500.0))


if __name__ == "__main__":
    pytest.main([__file__])
