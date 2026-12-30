# -*- coding: utf-8 -*-
"""Validate RADIS H2 B-X 4-temperature non-equilibrium spectra against
PyExoCross.

Window
------
89300-90900 cm-1 (~110-112 nm), the H2 B(1Sigma+)-X 0-0 band (0-0 at
90203 cm-1, 110.86 nm). Database: ExoMol H2 ARLR (recommended multi-state
line list).

Tests
-----
1. ``test_H2_BX_lte_vs_pyexocross``: RADIS ``non_eq(T,T,T)`` (optically thin)
   vs PyExoCross LTE (``abs_emi='Em'``). Validates line data, Einstein A,
   air broadening and the partition function. Acceptance: integral ratio
   within 1%.
2. ``test_H2_BX_noneq_vs_pyexocross``: RADIS ``non_eq(Tvib,Trot,Telec)``
   vs PyExoCross population NLTE (``nlte_method='P'``) fed with
   independently-generated 4-temperature Boltzmann populations. Validates the
   4-temperature population physics and the non-eq spectrum. Acceptance:
   integral ratio within 2%.
3. ``test_H2_BX_equilibrium_limit``: RADIS 3-temperature vs 4-temperature at
   the same T (self-consistency). Acceptance: ratio within 0.1%.

All comparisons are optically thin (``self_absorption=False``). The
PyExoCross emission coefficient (per molecule, cgs) is converted to a RADIS
comparable quantity by dividing the RADIS radiance by ``N*L`` (H2 number
density x path length).

These tests need an internet connection (they download the ExoMol H2 ARLR
database for both RADIS and PyExoCross) and a PyExoCross installation.
"""

import bz2
import os
import tempfile

import numpy as np
import pytest

px = pytest.importorskip("pyexocross")

from radis import SpectrumFactory, config
from radis.test.validation.exomol_noneq_diatomics.plot_3pane import plot_3pane

# Physical constants (cgs)
C2 = 1.4387768775039338  # hc/k, cm K
K_CGS = 1.380649e-16  # erg / K

# Spectral window and species
WMIN, WMAX = 89300.0, 90900.0
MOLECULE = "H2"
ISOTOPE = 1
PX_ISOTOPOLOGUE = "1H2"
DATASET = "ARLR"
PX_DB_URL = "https://www.exomol.com/db"
WSTEP = 0.01
CUTOFF = 100.0
PROFILE = "SciPyVoigt"

# Cache locations. For local re-runs, point these at an existing download via
# the RADIS_NONEQ_RADISDB / RADIS_NONEQ_PXDB environment variables; otherwise
# a fresh temp cache is used (downloaded on first run, needs_connection).
_CACHE = os.path.join(tempfile.gettempdir(), "radis_noneq_px_h2")
RADIS_DB = os.environ.get("RADIS_NONEQ_RADISDB") or os.path.join(_CACHE, "radisdb")
PX_DB = os.environ.get("RADIS_NONEQ_PXDB") or os.path.join(_CACHE, "pxdb")

# Optional three-pane comparison plots (plot=True) are saved here.
PLOT_DIR = os.path.join(tempfile.gettempdir(), "radis_noneq_validation_plots")

JNU_YLABEL = r"$j_\nu$ (erg s$^{-1}$ molecule$^{-1}$ sr$^{-1}$ cm$^{-1}$)"
H2_TITLE = r"H$_2$ B$^1\Sigma_u^+$ $-$ X, 1 bar, pure H$_2$"


def _save_3pane(
    w1_cm1, I1, w2_cm1, I2, title, fname, ref_label="PyExoCross", radis_label="RADIS"
):
    """Three-pane comparison plot of two per-molecule coefficients given on
    wavenumber (cm-1, ascending) grids; converted to nm for the plot."""
    path = plot_3pane(
        1e7 / w1_cm1[::-1],
        I1[::-1],
        1e7 / w2_cm1[::-1],
        I2[::-1],
        title,
        JNU_YLABEL,
        os.path.join(PLOT_DIR, fname),
        radis_label=radis_label,
        ref_label=ref_label,
    )
    print(f"3-pane plot saved: {path}")
    return path


# %% -----------------------------------------------------------------------
# Helpers
# ---------------------


def _number_density(T, pressure_bar=1.0):
    """H2 number density (molecules/cm3) for a pure gas at T, pressure."""
    P_dyn = pressure_bar * 1e6  # 1 bar = 1e6 dyn/cm2
    return P_dyn / (K_CGS * T)


def _ensure_px_data():
    """Download the PyExoCross copy of the ExoMol H2 ARLR files (if missing)."""
    import requests

    folder = os.path.join(PX_DB, "H2", "1H2", "ARLR")
    broad_folder = os.path.join(PX_DB, "H2", "1H2")
    os.makedirs(folder, exist_ok=True)
    files = [
        f"{PX_DB_URL}/H2/1H2/ARLR/1H2__ARLR.def.json",
        f"{PX_DB_URL}/H2/1H2/ARLR/1H2__ARLR.pf",
        f"{PX_DB_URL}/H2/1H2/ARLR/1H2__ARLR.states.bz2",
        f"{PX_DB_URL}/H2/1H2/ARLR/1H2__ARLR.trans.bz2",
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
    broad_url = f"{PX_DB_URL}/H2/1H2/1H2__air.broad"
    broad_path = os.path.join(broad_folder, "1H2__air.broad")
    if not (os.path.exists(broad_path) and os.path.getsize(broad_path) > 0):
        r = requests.get(broad_url, timeout=120)
        if r.status_code != 404:
            r.raise_for_status()
            with open(broad_path, "wb") as f:
                f.write(r.content)


def _radis_factory():
    config["DEFAULT_DOWNLOAD_PATH"] = RADIS_DB
    sf = SpectrumFactory(
        wavenum_min=WMIN,
        wavenum_max=WMAX,
        molecule=MOLECULE,
        isotope=ISOTOPE,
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
    return sf


def _radis_emission_per_molecule(s, Tgas):
    """RADIS optically-thin radiance converted to a per-molecule coefficient.

    Returns (wavenumber, coefficient) where the coefficient is the RADIS
    radiance divided by N*L (N = H2 number density at Tgas, L = 1 cm), in
    erg s-1 molecule-1 sr-1 cm (same cgs basis as the PyExoCross emission
    coefficient).
    """
    w, I = s.get("radiance_noslit", wunit="cm-1", Iunit="mW/cm2/sr/cm-1")
    I_cgs = I * 1e4  # mW/cm2/sr/cm-1 -> erg/s/cm2/sr/cm-1
    N = _number_density(Tgas)
    L = 1.0
    return w, I_cgs / (N * L)


def _px_emission(T_doppler, nlte_method="L", pop_file=None, save_path=None):
    """PyExoCross per-molecule emission coefficient (abs_emi='Em')."""
    if save_path is None:
        save_path = os.path.join(tempfile.gettempdir(), "radis_noneq_px_out")
    kwargs = dict(
        database="ExoMol",
        molecule=MOLECULE,
        isotopologue=PX_ISOTOPOLOGUE,
        dataset=DATASET,
        read_path=PX_DB + os.sep,
        save_path=save_path,
        min_range=WMIN,
        max_range=WMAX,
        bin_size=WSTEP,
        wn_wl="WN",
        wn_wl_unit="cm-1",
        temperatures=[T_doppler],
        pressures=[1.0],
        pressure_unit="bar",
        abs_emi="Em",
        profile=PROFILE,
        broadeners=["air"],
        ratios=[1.0],
        cutoff=CUTOFF,
        output="memory",
        verbose=False,
        log="none",
    )
    if nlte_method == "P":
        kwargs["nlte_method"] = "P"
        kwargs["nlte_path"] = pop_file
    res = px.cross_sections(**kwargs)
    w = np.asarray(res.coords["wavenumber"])
    vals = np.asarray(res.select(T=T_doppler, P=1.0))
    return w, vals


def _radis_non_eq(Tvib, Trot, Telec=None, Ttrans=None):
    sf = _radis_factory()
    kw = dict(Tvib=Tvib, Trot=Trot)
    if Telec is not None:
        kw["Telec"] = Telec
    if Ttrans is not None:
        kw["Ttrans"] = Ttrans
    return sf.non_eq_spectrum(**kw)


def _make_pop_file(Tvib, Trot, Telec, out_path):
    """Independently-generated 4-temperature Boltzmann populations for all
    H2 ARLR levels, standard decomposition: Te = min E per state,
    Evib = min E(state,v) - Te, Erot = E - Te - Evib.

    Written as a comma-separated 2-column file (id,population) as required by
    PyExoCross ``nlte_method='P'``.
    """
    states_path = os.path.join(PX_DB, "H2", "1H2", "ARLR", "1H2__ARLR.states.bz2")
    with bz2.open(states_path, "rt") as f:
        rows = [l.split() for l in f if l.strip()]
    ID = np.array([int(r[0]) for r in rows])
    E = np.array([float(r[1]) for r in rows])
    gtot = np.array([float(r[2]) for r in rows])
    Es = np.array([r[4] for r in rows])
    v = np.array([int(r[5]) for r in rows])

    Te = np.empty_like(E)
    Evib = np.empty_like(E)
    for s_name in np.unique(Es):
        m = Es == s_name
        Te_s = E[m].min()
        Te[m] = Te_s
        for vv in np.unique(v[m]):
            mv = m & (v == vv)
            Evib[mv] = E[mv].min() - Te_s
    Erot = E - Te - Evib
    pop = (
        gtot
        * np.exp(-C2 * Te / Telec)
        * np.exp(-C2 * Evib / Tvib)
        * np.exp(-C2 * Erot / Trot)
    )
    with open(out_path, "w") as f:
        for i, p in zip(ID, pop):
            f.write(f"{i},{p:.10e}\n")
    return out_path


def _integral_ratio(radis_w, radis_c, px_w, px_c):
    """Integral and peak ratio of the RADIS per-molecule coefficient to the
    PyExoCross emission coefficient (RADIS interpolated onto the PyX grid)."""
    radis_on_px = np.interp(px_w, radis_w, radis_c, left=0.0, right=0.0)
    ipk = int(np.nanargmax(px_c))
    peak_ratio = radis_on_px[ipk] / px_c[ipk]
    int_ratio = np.nansum(radis_on_px) / np.nansum(px_c)
    return peak_ratio, int_ratio


# %% -----------------------------------------------------------------------
# Tests
# ---------------------


@pytest.mark.needs_connection
def test_H2_BX_lte_vs_pyexocross(verbose=True, plot=False):
    """RADIS optically-thin LTE (non_eq at T,T,T) vs PyExoCross LTE emission."""
    _ensure_px_data()
    T = 10000.0

    s = _radis_non_eq(Tvib=T, Trot=T, Ttrans=T)
    w_r, I_r = _radis_emission_per_molecule(s, T)

    w_p, I_p = _px_emission(T, nlte_method="L")

    peak, integ = _integral_ratio(w_r, I_r, w_p, I_p)
    if verbose:
        print(f"H2 B-X LTE ({T}K): peak ratio={peak:.4f}, integral ratio={integ:.4f}")
    if plot:
        _save_3pane(
            w_r,
            I_r,
            w_p,
            I_p,
            f"{H2_TITLE}, T = {T:.0f} K (LTE)",
            "h2_bx_lte_vs_pyexocross_3pane.png",
        )
    assert np.isclose(
        integ, 1.0, rtol=0.01
    ), f"LTE integral ratio {integ:.4f} deviates from 1 by more than 1%"


@pytest.mark.needs_connection
def test_H2_BX_noneq_vs_pyexocross(verbose=True, plot=False):
    """RADIS 4-temperature non-eq vs PyExoCross population NLTE (method 'P')."""
    _ensure_px_data()
    Tvib, Trot, Telec = 2000.0, 1000.0, 10000.0

    pop_file = os.path.join(tempfile.gettempdir(), "radis_h2_pop.txt")
    _make_pop_file(Tvib, Trot, Telec, pop_file)

    s = _radis_non_eq(Tvib=Tvib, Trot=Trot, Telec=Telec, Ttrans=Trot)
    w_r, I_r = _radis_emission_per_molecule(s, Trot)  # N uses Ttrans=Trot

    w_p, I_p = _px_emission(Trot, nlte_method="P", pop_file=pop_file)

    peak, integ = _integral_ratio(w_r, I_r, w_p, I_p)
    if verbose:
        print(
            f"H2 B-X non-eq (Tvib={Tvib},Trot={Trot},Telec={Telec}): "
            f"peak ratio={peak:.4f}, integral ratio={integ:.4f}"
        )
    if plot:
        _save_3pane(
            w_r,
            I_r,
            w_p,
            I_p,
            (
                f"{H2_TITLE}, T$_{{trans}}$={Trot:.0f}, T$_{{rot}}$={Trot:.0f}, "
                f"T$_{{vib}}$={Tvib:.0f}, T$_{{elec}}$={Telec:.0f} K"
            ),
            "h2_bx_noneq_vs_pyexocross_3pane.png",
        )
    assert np.isclose(
        integ, 1.0, rtol=0.02
    ), f"non-eq integral ratio {integ:.4f} deviates from 1 by more than 2%"


@pytest.mark.needs_connection
def test_H2_BX_equilibrium_limit(verbose=True, plot=False):
    """RADIS 3-temperature vs 4-temperature at the same T must agree.

    non_eq(Tvib=T, Trot=T, Ttrans=T) (electronic defaults to Trot) and
    non_eq(Tvib=T, Trot=T, Telec=T, Ttrans=T) (explicit 4-temperature) both
    represent thermal equilibrium, so their integrated radiance must match.
    """
    _ensure_px_data()
    T = 10000.0

    s3 = _radis_non_eq(Tvib=T, Trot=T, Ttrans=T)
    s4 = _radis_non_eq(Tvib=T, Trot=T, Telec=T, Ttrans=T)

    I3 = s3.get_integral("radiance_noslit")
    I4 = s4.get_integral("radiance_noslit")
    ratio = I3 / I4
    if verbose:
        print(f"H2 B-X equilibrium limit ({T}K): 3T/4T ratio={ratio:.6f}")
    if plot:
        w4, I4_c = _radis_emission_per_molecule(s4, T)
        w3, I3_c = _radis_emission_per_molecule(s3, T)
        _save_3pane(
            w4,
            I4_c,
            w3,
            I3_c,
            f"{H2_TITLE}, T = {T:.0f} K (3T vs 4T equilibrium limit)",
            "h2_bx_equilibrium_limit_3pane.png",
            radis_label="RADIS 4T",
            ref_label="RADIS 3T",
        )
    assert np.isclose(
        ratio, 1.0, rtol=1e-3
    ), f"equilibrium-limit ratio {ratio:.6f} deviates from 1 by more than 0.1%"


if __name__ == "__main__":
    test_H2_BX_lte_vs_pyexocross(plot=True)
    test_H2_BX_noneq_vs_pyexocross(plot=True)
    test_H2_BX_equilibrium_limit(plot=True)
    print("ALL OK")
