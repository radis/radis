# -*- coding: utf-8 -*-
"""Tests for :py:mod:`radis.tools.new_fitting`"""

import pytest

from radis import SpectrumFactory
from radis.test.utils import setup_test_line_databases
from radis.tools.new_fitting import fit_spectrum


def _fit_nonLTE(
    monkeypatch, databank, model, true_params, offset=None, max_loop=200, **fit
):
    """Fit a non-LTE spectrum that RADIS calculated from ``true_params``, without downloads."""
    setup_test_line_databases()
    monkeypatch.setattr(
        SpectrumFactory,
        "fetch_databank",
        lambda self, _, load_columns: self.load_databank(databank, load_columns),
    )
    sf = SpectrumFactory(
        wavenum_min=model["wmin"],
        wavenum_max=model["wmax"],
        molecule=model["molecule"],
        isotope=model["isotope"],
        mole_fraction=model["mole_fraction"],
        wstep=model["wstep"],
        verbose=False,
    )
    sf.load_databank(databank, load_columns="noneq")
    s_exp = sf.non_eq_spectrum(**true_params).take("radiance_noslit")
    if offset is not None:
        s_exp = s_exp.offset(offset, "cm-1")

    s_best, result, _ = fit_spectrum(
        s_exp=s_exp,
        model={**model, "wunit": "cm-1", "databank": "test"},
        pipeline={
            "method": "lbfgsb",
            "fit_var": "radiance_noslit",
            "tol": 1e-20,
            "max_loop": max_loop,
        },
        verbose=False,
        show_plot=False,
        **fit,
    )
    return s_best, {name: param.value for name, param in result.params.items()}


def test_fit_nonLTE_offset_in_cm(monkeypatch):
    """An offset in cm-1 used to reach the SpectrumFactory as an unknown argument."""
    _, best = _fit_nonLTE(
        monkeypatch,
        "HITRAN-CO-TEST",
        model={
            "molecule": "CO",
            "isotope": "1",
            "wmin": 2125,
            "wmax": 2160,
            "mole_fraction": 0.01,
            "wstep": 0.01,
        },
        true_params={"Tvib": 1500, "Trot": 900},
        offset=0.03,
        fit_params={"Tvib": 1300, "Trot": 800, "offset": "0 cm-1"},
        bounds={"Tvib": [500, 3000], "Trot": [300, 2000], "offset": [-0.1, 0.1]},
    )
    assert best["offsetcm1"] == pytest.approx(0.03, abs=0.002)
    assert best["Tvib"] == pytest.approx(1500, rel=0.05)
    assert best["Trot"] == pytest.approx(900, rel=0.05)


def test_fit_nonLTE_multiple_Tvib(monkeypatch):
    """The best fit must be calculated with all vibrational temperatures."""
    s_best, best = _fit_nonLTE(
        monkeypatch,
        "HITEMP-CO2-TEST",
        model={
            "molecule": "CO2",
            "isotope": "1",
            "wmin": 2283.8,
            "wmax": 2285,
            "mole_fraction": 0.1,
            "wstep": 0.002,
        },
        true_params={"Tvib": (1000, 1000, 1800), "Trot": 600},
        max_loop=10,
        fit_params={"Tvib": [900, 900, 1500], "Trot": 500},
        bounds={"Tvib": [[300, 3000]] * 3, "Trot": [300, 2000]},
    )
    assert s_best.c["Tvib"] == f"{best['Tvib0']},{best['Tvib1']},{best['Tvib2']}"
