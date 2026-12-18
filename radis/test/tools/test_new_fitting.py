# -*- coding: utf-8 -*-
"""
Tests for :py:mod:`radis.tools.new_fitting`
"""

import pytest

from radis.tools.new_fitting import residual_NonLTE


class _FactoryCalled(Exception):
    """Raised by the fake factory to stop right after the model call."""


class _FakeSpectrumFactory:
    """Records the arguments ``residual_NonLTE`` computes the model with."""

    def non_eq_spectrum(self, **kwargs):
        self.kwargs = kwargs
        raise _FactoryCalled


@pytest.mark.fast
def test_residual_NonLTE_multiple_Tvib(*args, **kwargs):
    """Fit parameters Tvib0, Tvib1, ... are merged back into one Tvib tuple."""

    params = {"Tvib0": 1100.0, "Trot": 600.0, "Tvib1": 1200.0, "Tvib2": 1300.0}
    sf = _FakeSpectrumFactory()

    with pytest.raises(_FactoryCalled):
        residual_NonLTE(params, {}, None, sf, {}, verbose=False)

    assert sf.kwargs == {"Trot": 600.0, "Tvib": (1100.0, 1200.0, 1300.0)}


@pytest.mark.fast
def test_residual_NonLTE_single_Tvib(*args, **kwargs):
    """A single Tvib fit parameter is passed through unchanged."""

    params = {"Tvib": 1100.0, "Trot": 600.0, "offsetnm": 0.1}
    sf = _FakeSpectrumFactory()

    with pytest.raises(_FactoryCalled):
        residual_NonLTE(params, {}, None, sf, {}, verbose=False)

    assert sf.kwargs == {"Tvib": 1100.0, "Trot": 600.0}


if __name__ == "__main__":
    test_residual_NonLTE_multiple_Tvib()
    test_residual_NonLTE_single_Tvib()
