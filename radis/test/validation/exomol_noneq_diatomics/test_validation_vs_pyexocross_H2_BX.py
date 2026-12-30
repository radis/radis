# -*- coding: utf-8 -*-
"""Validate RADIS H2 B-X 3-temperature non-equilibrium absorption
cross-sections against PyExoCross.

Window
------
89300-90900 cm-1 (~110-112 nm), the H2 B(1Sigma+)-X 0-0 band (0-0 at
90203 cm-1, 110.86 nm). Database: ExoMol H2 ARLR (recommended multi-state
line list) in both codes.

Both codes compute the absorption cross-section per molecule
(cm2/molecule per cm-1) on the same wavenumber grid (wstep 0.01 cm-1), so
the curves are directly comparable in absolute value. The tests assert on
the integral ratio; with ``plot=True`` a three-pane comparison figure
(linear / log / difference) is saved to
``<tempdir>/radis_noneq_validation_plots/``.

Cases
-----
1. ``test_H2_BX_lte_vs_pyexocross``: T = 10000 K (LTE). Validates line
   data, Einstein A, air broadening and the partition function.
   Acceptance: integral ratio within 1%.
2. ``test_H2_BX_noneq_vs_pyexocross``: 3-temperature non-eq
   (Tvib=2000, Trot=1000, Telec=10000 K). PyExoCross is fed with
   independently generated 3-temperature Boltzmann populations
   (``nlte_method='P'``). Acceptance: integral ratio within 2%.
3. ``test_H2_BX_equilibrium_limit``: RADIS with and without explicit
   Telec at the same T (self-consistency). Acceptance: within 0.1%.

All comparisons are optically thin (``self_absorption=False``). These tests
need an internet connection (they download the ExoMol H2 ARLR database for
both RADIS and PyExoCross) and a PyExoCross installation.
"""

import bz2
import os
import tempfile

import numpy as np
import pytest

px = pytest.importorskip("pyexocross")

from radis import SpectrumFactory, config
from radis.test.validation.exomol_noneq_diatomics.plot_3pane import plot_3pane

# Spectral window and grid (same in both codes)
WMIN, WMAX = 89300.0, 90900.0
WSTEP = 0.01  # cm-1
C2 = 1.4387768775039338  # hc/k, cm K

# Cache locations. For local re-runs, point these at an existing download via
# the RADIS_NONEQ_RADISDB / RADIS_NONEQ_PXDB environment variables; otherwise
# a fresh temp cache is used (downloaded on first run, needs_connection).
_CACHE = os.path.join(tempfile.gettempdir(), "radis_noneq_px_h2")
RADIS_DB = os.environ.get("RADIS_NONEQ_RADISDB") or os.path.join(_CACHE, "radisdb")
PX_DB = os.environ.get("RADIS_NONEQ_PXDB") or os.path.join(_CACHE, "pxdb")

# Optional three-pane comparison plots (plot=True) are saved here.
PLOT_DIR = os.path.join(tempfile.gettempdir(), "radis_noneq_validation_plots")
H2_TITLE = r"H$_2$ B$^1\Sigma_u^+$ $-$ X, 1 bar, pure H$_2$"
SIGMA_YLABEL = r"$\sigma$ (cm$^2$ molecule$^{-1}$)"


def _ensure_px_data():
    """Download the PyExoCross copy of the ExoMol H2 ARLR files (if missing)."""
    import requests

    folder = os.path.join(PX_DB, "H2", "1H2", "ARLR")
    broad_folder = os.path.join(PX_DB, "H2", "1H2")
    os.makedirs(folder, exist_ok=True)
    files = [
        "https://www.exomol.com/db/H2/1H2/ARLR/1H2__ARLR.def.json",
        "https://www.exomol.com/db/H2/1H2/ARLR/1H2__ARLR.pf",
        "https://www.exomol.com/db/H2/1H2/ARLR/1H2__ARLR.states.bz2",
        "https://www.exomol.com/db/H2/1H2/ARLR/1H2__ARLR.trans.bz2",
    ]
    for url in files:
        path = os.path.join(folder, os.path.basename(url))
        if os.path.exists(path) and os.path.getsize(path) > 0:
            continue
        r = requests.get(url, timeout=300)
        r.raise_for_status()
        with open(path + ".part", "wb") as f:
            f.write(r.content)
        os.replace(path + ".part", path)
    # air broadening file (H2 has no self.broad on ExoMol)
    broad_url = "https://www.exomol.com/db/H2/1H2/1H2__air.broad"
    broad_path = os.path.join(broad_folder, "1H2__air.broad")
    if not (os.path.exists(broad_path) and os.path.getsize(broad_path) > 0):
        r = requests.get(broad_url, timeout=120)
        if r.status_code != 404:
            r.raise_for_status()
            with open(broad_path, "wb") as f:
                f.write(r.content)


def _radis_xsection(Tvib, Trot, Telec=None):
    """RADIS absorption cross-section (cm2/molecule per cm-1, nm grid)."""
    config["DEFAULT_DOWNLOAD_PATH"] = RADIS_DB
    sf = SpectrumFactory(
        wavenum_min=WMIN,
        wavenum_max=WMAX,
        molecule="H2",
        isotope=1,
        pressure=1,
        path_length=1,
        mole_fraction=1.0,
        wstep=WSTEP,
        verbose=0,
        self_absorption=False,
    )
    sf.warnings["ElectronicSpectraWarning"] = "ignore"
    sf.warnings["HighTemperatureWarning"] = "ignore"
    sf.fetch_databank("exomol", "default", load_energies=True)
    s = sf.non_eq_spectrum(Tvib=Tvib, Trot=Trot, Telec=Telec)
    return s.get("xsection", wunit="nm", copy=False, trim_nan=True)


def _px_xsection(T, nlte_method="L", pop_file=None):
    """PyExoCross absorption cross-section (cm2/molecule per cm-1, nm grid)."""
    kwargs = dict(
        database="ExoMol",
        molecule="H2",
        isotopologue="1H2",
        dataset="ARLR",
        read_path=PX_DB + os.sep,
        save_path=os.path.join(_CACHE, "pxcache"),
        min_range=WMIN,
        max_range=WMAX,
        bin_size=WSTEP,
        wn_wl="WN",
        wn_wl_unit="cm-1",
        temperatures=[T],
        pressures=[1.0],
        pressure_unit="bar",
        abs_emi="Abs",
        profile="SciPyVoigt",
        broadeners=["air"],
        ratios=[1.0],
        cutoff=100.0,
        output="memory",
        verbose=False,
        log="none",
    )
    if nlte_method != "L":
        kwargs["nlte_method"] = nlte_method
        kwargs["nlte_path"] = pop_file
    res = px.cross_sections(**kwargs)
    w = np.asarray(res.coords["wavenumber"])
    return 1e7 / w, np.asarray(res.select(T=T, P=1.0))


def _pop_file(Tvib, Trot, Telec, out_path):
    """3-temperature Boltzmann populations for all H2 ARLR levels, written
    as the comma-separated (id, population) file required by PyExoCross
    ``nlte_method='P'``. Standard decomposition: Te = min E per state,
    Evib = min E(state, v) - Te, Erot = E - Te - Evib."""
    states_path = os.path.join(PX_DB, "H2", "1H2", "ARLR", "1H2__ARLR.states.bz2")
    with bz2.open(states_path, "rt") as f:
        rows = [l.split() for l in f if l.strip()]
    ID = np.array([int(r[0]) for r in rows])
    E = np.array([float(r[1]) for r in rows])
    g = np.array([float(r[2]) for r in rows])
    Es = np.array([r[4] for r in rows])
    v = np.array([int(r[5]) for r in rows])
    Te = np.empty_like(E)
    Evib = np.empty_like(E)
    for name in np.unique(Es):
        m = Es == name
        Te[m] = E[m].min()
        for vv in np.unique(v[m]):
            Evib[m & (v == vv)] = E[m & (v == vv)].min() - E[m].min()
    pop = (
        g
        * np.exp(-C2 * Te / Telec)
        * np.exp(-C2 * Evib / Tvib)
        * np.exp(-C2 * (E - Te - Evib) / Trot)
    )
    with open(out_path, "w") as f:
        f.writelines(f"{i},{p:.10e}\n" for i, p in zip(ID, pop))
    return out_path


def _integral_ratio(w_r, I_r, w_p, I_p):
    """Integral and peak ratio of the RADIS cross-section to PyExoCross
    (RADIS interpolated onto the PyX grid). Both nm grids are descending
    (wavenumber-ascending), so they are sorted for np.interp."""
    o_r, o_p = np.argsort(w_r), np.argsort(w_p)
    radis_on_px = np.interp(w_p[o_p], w_r[o_r], I_r[o_r], left=0.0, right=0.0)
    ipk = int(np.nanargmax(I_p[o_p]))
    return radis_on_px[ipk] / I_p[o_p][ipk], np.nansum(radis_on_px) / np.nansum(I_p)


@pytest.mark.needs_connection
def test_H2_BX_lte_vs_pyexocross(verbose=True, plot=False):
    """RADIS LTE (10000 K) vs PyExoCross LTE: absorption cross-sections."""
    _ensure_px_data()
    T = 10000.0

    w_r, I_r = _radis_xsection(T, T)
    w_p, I_p = _px_xsection(T)

    peak, integ = _integral_ratio(w_r, I_r, w_p, I_p)
    if verbose:
        print(
            f"H2 B-X LTE ({T:.0f} K): peak ratio={peak:.4f}, integral ratio={integ:.4f}"
        )
    if plot:
        plot_3pane(
            w_r,
            I_r,
            w_p,
            I_p,
            f"{H2_TITLE}, T = {T:.0f} K (LTE)",
            SIGMA_YLABEL,
            os.path.join(PLOT_DIR, "h2_bx_lte_vs_pyexocross_3pane.png"),
            ref_label="PyExoCross",
        )
    assert np.isclose(
        integ, 1.0, rtol=0.01
    ), f"LTE integral ratio {integ:.4f} deviates from 1 by more than 1%"


@pytest.mark.needs_connection
def test_H2_BX_noneq_vs_pyexocross(verbose=True, plot=False):
    """RADIS 3-temperature non-eq vs PyExoCross (nlte_method='P'):
    absorption cross-sections."""
    _ensure_px_data()
    Tvib, Trot, Telec = 2000.0, 1000.0, 10000.0

    w_r, I_r = _radis_xsection(Tvib, Trot, Telec)
    pop_file = _pop_file(
        Tvib, Trot, Telec, os.path.join(tempfile.gettempdir(), "radis_h2_pop.txt")
    )
    w_p, I_p = _px_xsection(Trot, nlte_method="P", pop_file=pop_file)

    peak, integ = _integral_ratio(w_r, I_r, w_p, I_p)
    if verbose:
        print(
            f"H2 B-X non-eq (Tvib={Tvib:.0f}, Trot={Trot:.0f}, Telec={Telec:.0f} K): "
            f"peak ratio={peak:.4f}, integral ratio={integ:.4f}"
        )
    if plot:
        plot_3pane(
            w_r,
            I_r,
            w_p,
            I_p,
            (
                f"{H2_TITLE}, T$_{{vib}}$={Tvib:.0f}, T$_{{rot}}$={Trot:.0f}, "
                f"T$_{{elec}}$={Telec:.0f} K"
            ),
            SIGMA_YLABEL,
            os.path.join(PLOT_DIR, "h2_bx_noneq_vs_pyexocross_3pane.png"),
            ref_label="PyExoCross",
        )
    assert np.isclose(
        integ, 1.0, rtol=0.02
    ), f"non-eq integral ratio {integ:.4f} deviates from 1 by more than 2%"


@pytest.mark.needs_connection
def test_H2_BX_equilibrium_limit(verbose=True, plot=False):
    """Self-consistency: at the same T, with and without explicit Telec.

    Telec defaults to Trot, so ``non_eq_spectrum(Tvib=T, Trot=T)`` and
    ``non_eq_spectrum(Tvib=T, Trot=T, Telec=T)`` both represent thermal
    equilibrium; their integrated cross-sections must match.
    """
    T = 10000.0

    w3, I3 = _radis_xsection(T, T)
    w4, I4 = _radis_xsection(T, T, Telec=T)
    ratio = np.nansum(I4) / np.nansum(I3)
    if verbose:
        print(
            f"H2 B-X equilibrium limit ({T:.0f} K): Telec implicit/explicit ratio={ratio:.6f}"
        )
    if plot:
        plot_3pane(
            w4,
            I4,
            w3,
            I3,
            f"{H2_TITLE}, T = {T:.0f} K (implicit vs explicit Telec)",
            SIGMA_YLABEL,
            os.path.join(PLOT_DIR, "h2_bx_equilibrium_limit_3pane.png"),
            radis_label="RADIS (Telec=T)",
            ref_label="RADIS (Telec default)",
        )
    assert np.isclose(
        ratio, 1.0, rtol=1e-3
    ), f"equilibrium-limit ratio {ratio:.6f} deviates from 1 by more than 0.1%"


if __name__ == "__main__":
    test_H2_BX_lte_vs_pyexocross(plot=True)
    test_H2_BX_noneq_vs_pyexocross(plot=True)
    test_H2_BX_equilibrium_limit(plot=True)
    print("ALL OK")
