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


@pytest.mark.fast
def test_sparse_multigrid_noneq_matches_single_grid():
    """``multi_sparse_grid`` must reproduce the legacy single-grid
    non-equilibrium calculation (both abscoeff and emisscoeff) within a
    documented tolerance.

    The multi-sparse grid is built from line positions and broadening widths
    only, so it applies unchanged to non-equilibrium: populations,
    linestrength and emission integrals are grid-independent per-line
    quantities.  This test checks the non-eq path end to end
    (``SpectrumFactory.non_eq_spectrum`` -> ``_calc_broadening_noneq`` with
    the ``wavenumber_group=(grid, group)`` line splitting -> stitching of
    both abscoeff and emisscoeff on a common regular grid).

    Tolerances: the junction/interpolation error of the multi grid (the same
    effect already documented for equilibrium, PR #788) concentrates on the
    line wings; normalized to the spectrum maximum it stays below 2%, and the
    relative RMS over the absorption/emission lines below 5% for this case.
    """
    init_config = radis.config["SPARSE_WAVERANGE"]
    args = dict(
        molecule="CO2",
        isotope="1",
        wavenum_min=2380,
        wavenum_max=2398,
        pressure=0.1,
        mole_fraction=0.1,
        path_length=1,
        wstep=0.002,
        truncation=0.5,
        neighbour_lines=0,
        optimization=None,
        broadening_method="voigt_poly",  # same lineshape for both
        verbose=0,
    )
    try:
        radis.config["SPARSE_WAVERANGE"] = "multi_sparse_grid"
        sf = SpectrumFactory(**args)
        sf.load_databank("HITRAN-CO2-TEST")
        s_multi = sf.non_eq_spectrum(Tvib=2000, Trot=500)

        radis.config["SPARSE_WAVERANGE"] = False
        sf = SpectrumFactory(**args)
        sf.load_databank("HITRAN-CO2-TEST")
        s_single = sf.non_eq_spectrum(Tvib=2000, Trot=500)

        for quantity in ["abscoeff", "emisscoeff"]:
            max_diff_over_kmax, rel_rms = _sparse_grid_residual_metrics(
                s_single, s_multi, quantity
            )
            print(
                f"non-eq {quantity}: max|dk|/kmax={max_diff_over_kmax:.2e} "
                f"rel.RMS(lines)={rel_rms:.2e}"
            )
            assert max_diff_over_kmax < 2e-2, (
                f"multi_sparse_grid non-eq {quantity} deviates from the single"
                f" grid by max {max_diff_over_kmax:.2%} of the peak (tolerance 2%)"
            )
            assert rel_rms < 5e-2, (
                f"multi_sparse_grid non-eq {quantity} rel.RMS over lines ="
                f" {rel_rms:.2%} (tolerance 5%)"
            )
    finally:
        radis.config["SPARSE_WAVERANGE"] = init_config


# Written by AI: local helper, #1 (relative-RMS comparison of two spectra)
def _sparse_grid_residual_metrics(s_ref, s_other, quantity, thr=1e-2):
    """Return (max|dk|/kmax, rel.RMS over lines) of ``s_other`` vs ``s_ref``.

    ``s_other`` is interpolated on the ``s_ref`` wavenumber grid.  The
    relative RMS is computed on the points where the reference is above
    ``thr * max(reference)`` (the absorption/emission lines): the near-zero
    continuum between lines would otherwise dominate the norm.  Both spectra
    must share the same regular wavenumber grid (which the multigrid path
    guarantees after stitching).
    """
    w_ref = s_ref.get_wavenumber()
    w_other = s_other.get_wavenumber()
    k_ref = np.asarray(s_ref.get(quantity)[1])
    k_other = np.interp(w_ref, w_other, np.asarray(s_other.get(quantity)[1]))
    kmax = np.nanmax(np.abs(k_ref))
    d = np.abs(k_other - k_ref)
    sig = np.abs(k_ref) > thr * kmax
    with np.errstate(divide="ignore", invalid="ignore"):
        rel = np.abs(k_other - k_ref) / (np.abs(k_ref) + 1e-300)
    rel = rel[sig & ~np.isnan(rel)]
    rel_rms = float(np.sqrt(np.mean(rel**2))) if rel.size else float("nan")
    return float(np.nanmax(d / kmax)), rel_rms


if __name__ == "__main__":
    # save original config
    init_config0 = radis.config["SPARSE_WAVERANGE"]

    # test_sparse_waverange_single_mode()
    test_sparse_vs_regular_methods(plot=True)
    # test_sparse_with_optimization_raises_error()

    # put back initial config
    radis.config["SPARSE_WAVERANGE"] = init_config0
