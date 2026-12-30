# -*- coding: utf-8 -*-
"""Regression tests: RADIS H2 B-X spectra vs pre-calculated reference spectra.

The reference spectra were generated with the RADIS branch implementing
4-temperature (electronic) non-equilibrium spectra for ExoMol multi-state
diatomic molecules:

- Database: ExoMol H2 ARLR (recommended multi-state line list)
- Window: 89300-90900 cm-1 (110.0-112.0 nm), the B(1Sigma+)-X 0-0 band
  (0-0 at 90,203 cm-1, 110.9 nm)
- Conditions: 1 bar, 1 cm, pure H2, optically thin (self_absorption=False),
  air broadening, wstep 0.2 cm-1 (coarse grid: keeps the reference files
  under the 500 KB pre-commit limit; the test recomputes at the same
  resolution)
- Case 1 (LTE): Tvib=Trot=Ttrans=10000 K (optically-thin equilibrium)
- Case 2 (non-eq): Tvib=2000, Trot=1000, Telec=10000, Ttrans=1000 K

The tests recompute the spectra and compare against the stored reference
files (``wavelength_nm,radiance_W_cm2_nm_sr``), following the Specair OH A-X
pattern (see ``test_validation_vs_specair_OH_AX.py``). They need an internet
connection (ExoMol H2 ARLR download on first run).
"""

from os.path import join

import numpy as np
import pandas as pd
import pytest

from radis import Spectrum, SpectrumFactory
from radis.misc.printer import printm
from radis.test.utils import getValidationCase

WMIN, WMAX = 89300.0, 90900.0


def _load_reference(csv_path):
    """Load a reference CSV (wavelength_nm, radiance_W_cm2_nm_sr) as a
    Spectrum object."""
    data = pd.read_csv(csv_path)
    w = data.iloc[:, 0].values  # nm
    I = data.iloc[:, 1].values
    mask = ~np.isnan(I)
    w, I = w[mask], I[mask]
    idx = np.argsort(w)
    return Spectrum.from_array(
        w[idx], I[idx], "radiance", wunit="nm", unit="W/cm2/nm/sr", name="reference"
    )


def _setup_H2_factory():
    """Create a SpectrumFactory for the H2 B-X band (89300-90900 cm-1)."""
    sf = SpectrumFactory(
        wavenum_min=WMIN,
        wavenum_max=WMAX,
        molecule="H2",
        isotope=1,
        pressure=1,
        path_length=1,
        mole_fraction=1.0,
        wstep=0.2,
        verbose=0,
        self_absorption=False,
    )
    sf.warnings["ElectronicSpectraWarning"] = "ignore"
    sf.warnings["HighTemperatureWarning"] = "ignore"
    sf.fetch_databank("exomol", "default", load_energies=True)
    return sf


def _compare_to_reference(s_radis, s_ref):
    """Compare a RADIS spectrum to a reference spectrum.

    Returns (integral ratio, max absolute difference in units of the
    reference peak). The RADIS spectrum is interpolated onto the reference
    grid (the grids are identical in practice).
    """
    w_r, I_r = s_radis.get("radiance_noslit", wunit="nm", Iunit="W/cm2/nm/sr")
    w_f, I_f = s_ref.get("radiance", wunit="nm", Iunit="W/cm2/nm/sr")
    # RADIS returns the nm grid descending (wavenumber-ascending order);
    # np.interp requires an ascending x.
    idx_r = np.argsort(w_r)
    I_r_on_f = np.interp(w_f, w_r[idx_r], I_r[idx_r], left=0.0, right=0.0)
    int_ratio = np.nansum(I_r_on_f) / np.nansum(I_f)
    peak = np.nanmax(np.abs(I_f))
    max_diff = np.nanmax(np.abs(I_r_on_f - I_f)) / peak
    return int_ratio, max_diff


@pytest.mark.needs_connection
def test_H2_BX_lte_vs_reference(verbose=True, plot=False):
    """RADIS optically-thin LTE (10000 K) vs pre-calculated reference."""
    s_ref = _load_reference(
        getValidationCase(
            join(
                "test_validation_H2_BX_reference_data", "radiance_H2_BX_LTE_T10000.csv"
            )
        )
    )

    s = _setup_H2_factory().non_eq_spectrum(
        Tvib=10000, Trot=10000, Ttrans=10000, name="RADIS"
    )

    int_ratio, max_diff = _compare_to_reference(s, s_ref)
    if verbose:
        printm(
            f">>> H2 B-X LTE 10000 K: integral ratio = {int_ratio:.6f}, "
            f"max|diff|/peak = {max_diff:.3e}"
        )

    assert np.isclose(
        int_ratio, 1.0, rtol=1e-5
    ), f"Regression: LTE integral ratio {int_ratio:.6f} deviates from 1"
    assert (
        max_diff < 1e-4
    ), f"Regression: LTE max|diff|/peak {max_diff:.3e} exceeds 1e-4"


@pytest.mark.needs_connection
def test_H2_BX_noneq_vs_reference(verbose=True, plot=False):
    """RADIS 4-temperature non-eq (Tvib=2000, Trot=1000, Telec=10000,
    Ttrans=1000) vs pre-calculated reference."""
    s_ref = _load_reference(
        getValidationCase(
            join(
                "test_validation_H2_BX_reference_data",
                "radiance_H2_BX_noneq_Tvib2000_Trot1000_Telec10000.csv",
            )
        )
    )

    s = _setup_H2_factory().non_eq_spectrum(
        Tvib=2000, Trot=1000, Telec=10000, Ttrans=1000, name="RADIS"
    )

    int_ratio, max_diff = _compare_to_reference(s, s_ref)
    if verbose:
        printm(
            f">>> H2 B-X non-eq (Tvib=2000, Trot=1000, Telec=10000): "
            f"integral ratio = {int_ratio:.6f}, max|diff|/peak = {max_diff:.3e}"
        )

    assert np.isclose(
        int_ratio, 1.0, rtol=1e-5
    ), f"Regression: non-eq integral ratio {int_ratio:.6f} deviates from 1"
    assert (
        max_diff < 1e-4
    ), f"Regression: non-eq max|diff|/peak {max_diff:.3e} exceeds 1e-4"


if __name__ == "__main__":
    test_H2_BX_lte_vs_reference()
    test_H2_BX_noneq_vs_reference()
    print("ALL OK")
