"""Tests for :mod:`radis.misc.curve`."""

import warnings

import numpy as np
import pytest

from radis.misc import (
    curve_add,
    curve_distance,
    curve_divide,
    curve_multiply,
    curve_substract,
)


@pytest.mark.fast
def test_curve_distance_identical():
    """Identical curves have zero regularized distance on matching grids."""
    w = np.array([1.0, 2.0, 3.0, 4.0])
    intensity = np.array([0.0, 1.0, 2.0, 4.0])

    w_out, dist = curve_distance(w, intensity, w, intensity)

    assert np.array_equal(w_out, w)
    assert np.allclose(dist, 0.0)


@pytest.mark.fast
def test_curve_distance_out_of_bounds():
    """Out-of-bounds points are NaN when discarded, finite otherwise."""
    w1 = np.array([0.0, 1.0, 2.0, 3.0, 4.0])
    i1 = np.array([0.0, 2.0, 8.0, 10.0, 10.0])
    w2 = np.array([1.0, 2.0, 3.0])
    i2 = np.array([0.0, 10.0, 20.0])

    _, dist_discarded = curve_distance(w1, i1, w2, i2, discard_out_of_bounds=True)
    assert np.isnan(dist_discarded[0])
    assert np.isnan(dist_discarded[-1])

    w_kept, dist_kept = curve_distance(w1, i1, w2, i2, discard_out_of_bounds=False)
    assert np.array_equal(w_kept, w1)
    assert np.all(np.isfinite(dist_kept))
    assert np.allclose(dist_discarded[1:-1], dist_kept[1:-1])
    c1 = np.column_stack((w1 / 4.0, i1 / 10.0))
    c2 = np.column_stack((w2 / 2.0, i2 / 20.0))
    expected = np.sqrt(((c1[:, None, :] - c2[None, :, :]) ** 2).sum(axis=2)).min(axis=1)
    assert np.allclose(dist_kept, expected)


@pytest.mark.fast
def test_curve_add_same_and_interpolated_grid():
    """curve_add works on matching grids, interpolated grids, and out-of-bounds."""
    w1 = np.array([0.0, 1.0, 2.0, 3.0])
    i1 = np.array([10.0, 20.0, 30.0, 40.0])
    i2 = np.array([1.0, 2.0, 3.0, 4.0])

    w_out, result = curve_add(w1, i1, w1, i2, is_sorted=True)
    assert np.array_equal(w_out, w1)
    assert np.allclose(result, np.array([11.0, 22.0, 33.0, 44.0]))

    w2 = np.array([0.5, 1.5, 2.5])
    i2_sub = np.array([1.0, 3.0, 5.0])
    _, result_interp = curve_add(w1, i1, w2, i2_sub, is_sorted=True)
    assert np.isnan(result_interp[0])
    assert np.isnan(result_interp[-1])
    assert np.allclose(result_interp[1:3], np.array([22.0, 34.0]))


@pytest.mark.fast
def test_curve_add_unsorted_preserves_order():
    """Unsorted inputs are sorted internally and returned in original w1 order."""
    w1 = np.array([3.0, 1.0, 2.0, 0.0])
    i1 = np.array([30.0, 10.0, 20.0, 0.0])
    w2 = np.array([2.0, 0.0, 3.0, 1.0])
    i2 = np.array([2.0, 0.0, 3.0, 1.0])
    w1_orig, i1_orig = w1.copy(), i1.copy()
    w2_orig, i2_orig = w2.copy(), i2.copy()

    w_out, result = curve_add(w1, i1, w2, i2, is_sorted=False)
    assert np.array_equal(w_out, w1_orig)
    assert np.array_equal(w1, w1_orig)
    assert np.array_equal(i1, i1_orig)
    assert np.array_equal(w2, w2_orig)
    assert np.array_equal(i2, i2_orig)
    assert np.allclose(result, np.array([33.0, 11.0, 22.0, 0.0]))


@pytest.mark.fast
def test_curve_substract_and_multiply():
    """curve_substract and curve_multiply handle interpolation and unsorted input."""
    w1 = np.array([2.0, 3.0, 1.0])
    i1 = np.array([10.0, 15.0, 5.0])
    w2 = np.array([3.0, 1.0, 2.0])
    i2 = np.array([5.0, 1.0, 3.0])

    w_sub, diff = curve_substract(w1, i1, w2, i2, is_sorted=False)
    assert np.array_equal(w_sub, w1)
    assert np.allclose(diff, np.array([7.0, 10.0, 4.0]))

    w_mul, prod = curve_multiply(w1, i1, w2, i2, is_sorted=False)
    assert np.array_equal(w_mul, w1)
    assert np.allclose(prod, np.array([30.0, 75.0, 5.0]))


@pytest.mark.fast
def test_curve_substract_and_multiply_quadratic():
    """Higher-order interpolation kind is forwarded accurately."""
    w1 = np.array([1.0, 2.0, 3.0, 4.0])
    i1 = w1**2
    w2 = np.array([0.0, 1.5, 2.5, 3.5, 5.0])
    i2 = w2**2

    _, diff = curve_substract(w1, i1, w2, i2, is_sorted=True, kind="quadratic")
    assert np.allclose(diff, 0.0, atol=1e-12)

    _, prod = curve_multiply(w1, i1, w2, i2, is_sorted=True, kind="quadratic")
    assert np.allclose(prod, w1**4, atol=1e-10)


@pytest.mark.fast
def test_curve_divide_modes_and_nan_warning():
    """curve_divide supports interpolation=1/2 and warns only when NaNs appear."""
    w1 = np.array([1.0, 2.0, 3.0, 4.0])
    i1 = np.array([10.0, 40.0, 30.0, 80.0])
    w2 = np.array([2.0, 3.0])
    i2 = np.array([4.0, 6.0])

    with pytest.warns(UserWarning, match="Presence of NaN in curve_divide"):
        w_out1, div1 = curve_divide(w1, i1, w2, i2, is_sorted=True, interpolation=1)
    assert np.array_equal(w_out1, w1)
    assert np.isnan(div1[0]) and np.isnan(div1[-1])
    assert np.allclose(div1[1:3], np.array([10.0, 5.0]))

    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        w_out2, div2 = curve_divide(w1, i1, w2, i2, is_sorted=True, interpolation=2)
    assert np.array_equal(w_out2, w2)
    assert np.allclose(div2, np.array([10.0, 5.0]))
    assert not any("Presence of NaN" in str(w.message) for w in caught)


@pytest.mark.fast
def test_curve_divide_unsorted_inputs():
    """curve_divide aligns unsorted curves for both interpolation modes."""
    w1 = np.array([4.0, 1.0, 3.0, 2.0])
    i1 = np.array([12.0, 2.0, 18.0, 4.0])
    w2 = np.array([3.0, 2.0])
    i2 = np.array([3.0, 2.0])

    with pytest.warns(UserWarning, match="Presence of NaN in curve_divide"):
        w_out1, div1 = curve_divide(w1, i1, w2, i2, is_sorted=False, interpolation=1)
    assert np.array_equal(w_out1, w1)
    assert np.isnan(div1[0]) and np.isnan(div1[1])
    assert np.allclose(div1[2:], np.array([6.0, 2.0]))

    w_out2, div2 = curve_divide(w1, i1, w2, i2, is_sorted=False, interpolation=2)
    assert np.array_equal(w_out2, w2)
    assert np.allclose(div2, np.array([6.0, 2.0]))


@pytest.mark.fast
def test_curve_interpolate_high_resolution_warning():
    """Warn when the first curve has finer spacing (>2x) than the second."""
    w1 = np.linspace(0.0, 10.0, 101)
    i1 = np.sin(w1)
    w2 = np.linspace(0.0, 10.0, 11)
    i2 = 2.0 * w2 + 1.0

    with pytest.warns(UserWarning, match="First spectrum has more resolution than 2nd"):
        w_out, result = curve_add(w1, i1, w2, i2, is_sorted=True)

    assert np.array_equal(w_out, w1)
    assert np.allclose(result, i1 + (2.0 * w1 + 1.0))
