# -*- coding: utf-8 -*-
"""
Created on Tue Nov 21 08:56:12 2017

@author: erwan

Examples
--------

Run all tests:

>>> pytest       (in command line, in project folder)

Run only fast tests (i.e: tests that have a 'fast' label)

>>> pytest -m fast





"""

import matplotlib.pyplot as plt
import pytest

from radis import get_residual
from radis.lbl import SpectrumFactory
from radis.los import MergeSlabs
from radis.misc.printer import printm


@pytest.mark.needs_connection
@pytest.mark.usefixtures("no_sparse_waverange")
def test_plot_all_CO2_bandheads(verbose=True, plot=False, *args, **kwargs):
    """In this test we use the :meth:`~radis.lbl.bands.BandFactory.non_eq_bands`
    method to calculate separately all vibrational bands of CO2, and compare
    them with the final Spectrum.

    """

    # Note: only with iso1 at the moment
    # ('hitran_co2_626_bandhead_4165_4200nm' has only iso=1)

    if plot:  # Make sure matplotlib is interactive so that test are not stuck in pytest
        plt.ion()

    Tgas = 1000

    sf = SpectrumFactory(
        wavelength_min=4165,
        wavelength_max=4200,
        mole_fraction=1,
        path_length=0.3,
        cutoff=1e-23,
        molecule="CO2",
        truncation=5,
        neighbour_lines=5,
        isotope="1",
        optimization=None,
        verbose=verbose,
    )
    sf.warnings["MissingSelfBroadeningWarning"] = "ignore"
    sf.warnings["NegativeEnergiesWarning"] = "ignore"
    sf.warnings["HighTemperatureWarning"] = "ignore"
    sf.load_databank("HITRAN-CO2-TEST")

    s_tot = sf.non_eq_spectrum(Tvib=Tgas, Trot=Tgas)
    s_bands = sf.non_eq_bands(Tvib=Tgas, Trot=Tgas)

    if verbose:
        printm(f"{len(s_bands)} bands in spectrum")

    assert len(s_bands) == 3

    s_merged = MergeSlabs(*list(s_bands.values()))
    s_merged.name = "Merged bands"

    # %%
    if plot:
        s_tot.apply_slit(1, "nm")
        s_tot.name = "Full spectrum"
        s_tot.plot("radiance", wunit="nm", lw=3)
        for band, s in s_bands.items():
            s.plot(wunit="nm", nfig="same")
        s_merged.apply_slit(1, "nm")
        s_merged.plot("radiance", wunit="nm", nfig="same", lw=2)
        plt.legend(loc="upper left")
        plt.ylim(ymax=0.25)

    # Ensure that recombining gives the same
    assert s_tot.compare_with(s_merged, "radiance_noslit", plot=False)

    if verbose:
        printm("Recombining bands give the same Spectrum")

    # %% Compare with equilibrium bands now
    s_bands_eq = sf.eq_bands(Tgas)
    s_merged_eq = MergeSlabs(*list(s_bands_eq.values()))

    assert get_residual(s_tot, s_merged_eq, "radiance_noslit") < 1.5e-5


# Written by AI: eq/non-eq bands with the multi-sparse grid (PR #788)
def test_bands_multisparse_matches_single_grid():
    """``eq_bands`` / ``non_eq_bands`` must run with the multi-sparse grid and
    reproduce the legacy single-grid per-band spectra, and the per-band
    multi-grid spectra must sum back to the full multi-grid spectrum.

    The multi-sparse grid splits the lines in (grid, group) chunks exactly as
    the full-spectrum path (``_calc_broadening`` / ``_calc_broadening_noneq``),
    so the sum of the band spectra is the full spectrum up to interpolation
    round-off.  The per-band accuracy vs the single grid is the same
    junction/interpolation error as the full spectrum (documented in
    ``test_sparse_multigrid_noneq_matches_single_grid``).
    """
    import numpy as np

    import radis
    from radis.lbl import SpectrumFactory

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
        broadening_method="voigt_poly",
        verbose=0,
    )
    init = radis.config["SPARSE_WAVERANGE"]
    try:
        radis.config["SPARSE_WAVERANGE"] = "multi_sparse_grid"
        sf = SpectrumFactory(**args)
        sf.load_databank("HITRAN-CO2-TEST")
        s_full_multi = sf.non_eq_spectrum(Tvib=2000, Trot=500)
        w_full = s_full_multi.get_wavenumber()
        k_full_multi = np.asarray(s_full_multi.get("abscoeff"))[1]
        full_peaks = {
            quantity: max(
                np.nanmax(np.abs(np.asarray(s_full_multi.get(quantity))[1])), 1e-30
            )
            for quantity in ["abscoeff", "emisscoeff"]
        }
        s_bands_multi = sf.non_eq_bands(Tvib=2000, Trot=500)

        radis.config["SPARSE_WAVERANGE"] = False
        sf = SpectrumFactory(**args)
        sf.load_databank("HITRAN-CO2-TEST")
        s_bands_single = sf.non_eq_bands(Tvib=2000, Trot=500)

        assert set(s_bands_multi) == set(
            s_bands_single
        ), "multi_sparse_grid must return the same vibrational bands"

        # (1) per-band multi-grid must match the single-grid per-band spectra.
        # Tolerances are normalized to the FULL spectrum peak of each quantity
        # (the junction error of the multi grid concentrates on line wings;
        # for weak bands the same absolute deviation is a larger fraction of
        # the band's own small peak, but stays well below it).
        for quantity in ["abscoeff", "emisscoeff"]:
            kmax_full = full_peaks[quantity]
            for band in s_bands_multi:
                w_m = s_bands_multi[band].get_wavenumber()
                w_s = s_bands_single[band].get_wavenumber()
                k_m = np.asarray(s_bands_multi[band].get(quantity))[1]
                k_s = np.asarray(s_bands_single[band].get(quantity))[1]
                d = np.abs(np.interp(w_m, w_s, k_s) - k_m)
                assert np.nanmax(d) / kmax_full < 2e-2, (
                    f"multi_sparse_grid band {band} {quantity} deviates from the"
                    f" single grid by max {(np.nanmax(d) / kmax_full):.2%} of the"
                    " full-spectrum peak"
                )
                assert np.nanmax(d) / max(np.nanmax(np.abs(k_s)), 1e-30) < 5e-2, (
                    f"multi_sparse_grid band {band} {quantity} deviates from the"
                    f" single grid by max"
                    f" {(np.nanmax(d) / max(np.nanmax(np.abs(k_s)), 1e-30)):.2%}"
                    " of its own peak"
                )

        # (2) the bands must sum back to the full multi-grid spectrum
        summed = np.zeros_like(k_full_multi)
        for band, s in s_bands_multi.items():
            w = s.get_wavenumber()
            k = np.asarray(s.get("abscoeff"))[1]
            summed += np.where(
                np.isnan(np.interp(w_full, w, k)), 0.0, np.interp(w_full, w, k)
            )
        assert (
            np.nanmax(np.abs(summed - k_full_multi)) / full_peaks["abscoeff"] < 5e-3
        ), (
            "multi_sparse_grid bands must sum back to the full spectrum (they"
            f" share the same (grid, group) line splitting, residual"
            f" {np.nanmax(np.abs(summed - k_full_multi)) / full_peaks['abscoeff']:.2%})"
        )
    finally:
        radis.config["SPARSE_WAVERANGE"] = init


def run_testcases(verbose=True, plot=False, warnings=True, *args, **kwargs):

    test_plot_all_CO2_bandheads(plot=plot)


if __name__ == "__main__":

    printm("test_overp.py:", run_testcases(plot=True))
