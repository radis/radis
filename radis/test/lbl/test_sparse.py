# -*- coding: utf-8 -*-
"""
Created on Fri Sep  5 17:34:58 2025

@author: Nicolas Minesi
"""

import numpy as np
import pytest

import radis
from radis import SpectrumFactory, get_residual, plot_diff

radis.config["DEBUG_MODE"] = True
sf_args = {
    # "wavenum_min": 3800,
    # "wavenum_max": 4500,
    # "wavenum_min": 500,
    # "wavenum_max": 10000,
    "molecule": "CO",
    "wavenum_min": 2000,
    "wavenum_max": 2300,
    ####
    "path_length": 0.1,
    "mole_fraction": 0.2,
    "isotope": 1,
    "pressure": 1e-5,
    "wstep": 0.004,
    "save_memory": False,
    "verbose": False,
}


@pytest.mark.fast
def test_sparse_vs_regular_methods(plot=False):
    import matplotlib.pyplot as plt

    # save original config
    init_config = radis.config["SPARSE_WAVERANGE"]

    try:
        for broadening_method in ["voigt_poly"]:
            # for broadening_method in ["voigt", 'convolve']: #the convolve method is simply too long

            # Compute Multi-grid
            radis.config["SPARSE_WAVERANGE"] = "multi_sparse_grid"
            sf = SpectrumFactory(
                **sf_args, optimization=None, broadening_method=broadening_method
            )
            sf.fetch_databank("hitran")
            s_multi = sf.eq_spectrum(700)
            s_multi.name = f"Multi grid : {s_multi.c['calculation_time']:.1f}s"

            for type_sparse in ["False", "simple"]:
                radis.config["SPARSE_WAVERANGE"] = type_sparse

                for optim in [None, "simple", "min-RMS"]:
                    # for optim in ["simple", "min-RMS"]:
                    # NOW compute a Spectrum
                    sf = SpectrumFactory(
                        **sf_args,
                        optimization=optim,
                        broadening_method=broadening_method,
                    )
                    # sf.fetch_databank("hitran")
                    sf.load_databank("HITRAN-CO-TEST")
                    s_single = sf.eq_spectrum(700)
                    s_single.name = f"1 grid : {s_single.c['calculation_time']:.1f}s"

                    if plot:
                        plot_diff(
                            s_single,
                            s_multi,
                            "abscoeff",
                            yscale="log",
                            method="diff",
                            title=f"Optimization x broad. method: {optim} x {broadening_method}",
                        )

                    residual = get_residual(s_single, s_multi, "abscoeff")
                    print(f"******** {optim}: {residual:.2e} ********")
                    assert np.isclose(residual, 0, atol=1e-8)  # 10)
    finally:
        plt.close("all")
        radis.config["SPARSE_WAVERANGE"] = init_config


@pytest.mark.fast
def test_sparse_with_optimization_raises_error():
    """Test that multi_sparse_grid with non-valid optimization or broadening_method raises ValueError."""

    import pytest

    init_config = radis.config["SPARSE_WAVERANGE"]
    radis.config["SPARSE_WAVERANGE"] = "multi_sparse_grid"
    # mark the flag as explicitly set, so the factory raises instead of falling back
    radis.config._user_set.add("SPARSE_WAVERANGE")

    try:
        for optim in ["simple", "min-RMS"]:
            with pytest.raises(ValueError):
                sf = SpectrumFactory(
                    **sf_args,
                    optimization=optim,
                )

        for broadening_method in ["voigt", "convolve"]:
            with pytest.raises(ValueError):
                sf = SpectrumFactory(
                    **sf_args,
                    optimization=None,
                    broadening_method=broadening_method,
                )
                sf.fetch_databank("hitran")  # to avoid flake8 error in linting
    finally:
        radis.config["SPARSE_WAVERANGE"] = init_config
        radis.config._user_set.discard("SPARSE_WAVERANGE")


@pytest.mark.fast
def test_sparse_waverange_single_mode():
    """A change in the config should change the attribute sparse_waverange."""

    init_config = radis.config["SPARSE_WAVERANGE"]

    try:
        for value, expected_sparse_waverange in [
            (False, False),
            ("auto", "simple"),  # Legacy value - same behavior
            ("True", "simple"),  # Legacy value - closest bahvior
            ("simple", "simple"),
            ("multi_sparse_grid", "multi_sparse_grid"),
        ]:
            radis.config["SPARSE_WAVERANGE"] = value
            sf = SpectrumFactory(**sf_args)
            print(value, expected_sparse_waverange)
            assert sf.sparse_waverange == expected_sparse_waverange
    finally:
        radis.config["SPARSE_WAVERANGE"] = init_config


@pytest.mark.fast
def test_sparse_multigrid_accuracy_high_pressure():
    """multi_sparse_grid must stay close to the legacy single-grid calculation,
    even at high pressure where lines are broad: the finest-grid kernel must
    then cover the line centers (a few HWHM), not just 40*wstep."""
    init_config = radis.config["SPARSE_WAVERANGE"]
    try:
        args = dict(
            molecule="CO",
            isotope="1,2,3",
            wavenum_min=2100,
            wavenum_max=2300,
            pressure=20,  # bar: broad lines
            mole_fraction=0.1,
            path_length=1,
            truncation=10,
            neighbour_lines=0,
            optimization=None,
            broadening_method="voigt_poly",  # same lineshape for both
            verbose=0,
        )
        radis.config["SPARSE_WAVERANGE"] = "multi_sparse_grid"
        sf = SpectrumFactory(**args)
        sf.load_databank("HITRAN-CO-TEST")
        s_multi = sf.eq_spectrum(700)

        radis.config["SPARSE_WAVERANGE"] = False
        sf = SpectrumFactory(**args)
        sf.load_databank("HITRAN-CO-TEST")
        s_single = sf.eq_spectrum(700)

        residual = get_residual(s_multi, s_single, "abscoeff")
        print(f"residual multi vs single grid (20 bar): {residual:.2e}")
        assert residual < 1e-3
    finally:
        radis.config["SPARSE_WAVERANGE"] = init_config


@pytest.mark.fast
def test_sparse_multigrid_small_truncation_does_not_crash():
    """Regression test: a user ``truncation`` smaller than the finest grid's
    kernel half-width (``2*hwhm_max`` of the broadest line) must not crash.

    The multigrid trimming loop used to strip grids until one remained and
    then indexed ``[-2]`` -> IndexError. This happens for broad, high-pressure
    lines with a small truncation (see the plot_SpecDatabase example: OH at
    10 bar, hwhm ~ 3 cm-1, truncation=5 cm-1).

    Why these parameters? CO at 50 bar gives hwhm_max ~ 2 cm-1, so the
    finest-grid half-width trunc0 = max(40*wstep, 2*hwhm_max) ~ 4 cm-1. With
    truncation=2 (< trunc0), the initial array [trunc0, 10, 2] is trimmed
    twice -> [2]: a single grid on which the old code indexed [-2] and hit
    the IndexError above. CO + HITRAN-CO-TEST keeps the test offline.
    """
    init_config = radis.config["SPARSE_WAVERANGE"]
    try:
        radis.config["SPARSE_WAVERANGE"] = "multi_sparse_grid"
        sf = SpectrumFactory(
            molecule="CO",
            isotope="1",
            wavenum_min=2100,
            wavenum_max=2300,
            pressure=50,  # bar: broad lines (hwhm ~ 2 cm-1)
            mole_fraction=0.1,
            path_length=1,
            truncation=2,  # < 2*hwhm_max -> must fall back to a single grid
            wstep=0.01,
            optimization=None,
            broadening_method="voigt_poly",
            verbose=0,
        )
        sf.load_databank("HITRAN-CO-TEST")
        s_multi = sf.eq_spectrum(700)  # used to raise IndexError
    finally:
        radis.config["SPARSE_WAVERANGE"] = init_config

    assert np.isfinite(s_multi.get("abscoeff")).all()


if __name__ == "__main__":
    # save original config
    init_config0 = radis.config["SPARSE_WAVERANGE"]

    # test_sparse_waverange_single_mode()
    test_sparse_vs_regular_methods(plot=True)
    # test_sparse_with_optimization_raises_error()

    # put back initial config
    radis.config["SPARSE_WAVERANGE"] = init_config0
