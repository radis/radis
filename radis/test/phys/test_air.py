# -*- coding: utf-8 -*-
"""
Test air index dispersion and vacuum/air wavelength conversions
"""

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


if __name__ == "__main__":
    pytest.main([__file__])
