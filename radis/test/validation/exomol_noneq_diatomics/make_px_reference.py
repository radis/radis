# -*- coding: utf-8 -*-
"""Generate the PyExoCross reference cross-sections used by
``test_validation_vs_pyexocross_H2_BX.py``.

The test compares RADIS against these stored curves, so PyExoCross is not
required at test time (CI). Re-run this script only if the PyExoCross
version or the ExoMol H2 ARLR dataset changes (the curves were generated
with PyExoCross 1.1.23 and ExoMol H2 ARLR, version 20220818).

Requirements: PyExoCross installed, internet access (downloads the ExoMol
H2 ARLR files for PyExoCross on first run).

Run (radis-paper env) from anywhere:
    python radis/test/validation/exomol_noneq_diatomics/make_px_reference.py

Outputs (in ``test_validation_vs_pyexocross_H2_BX_data/`` next to this
file, columns ``wavenumber_cm1,xsection_cm2_molecule``):
    xsection_H2_BX_LTE_T10000.csv
    xsection_H2_BX_noneq_Tvib2000_Trot1000_Telec10000.csv
"""

import bz2
import os
import tempfile

import numpy as np
import pyexocross as px

# Spectral window and grid. The reference is stored on a 0.1 cm-1 grid
# (16 001 points): the H2 B-X lines are several cm-1 wide at 10 000 K, so
# this is well resolved, and it keeps the CSVs under the 500 KB pre-commit
# large-file limit. The test computes RADIS at 0.01 cm-1 and interpolates
# onto this grid.
WMIN, WMAX = 89300.0, 90900.0
WSTEP = 0.1  # cm-1
C2 = 1.4387768775039338  # hc/k, cm K

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "test_validation_vs_pyexocross_H2_BX_data")

# PyExoCross database cache (RADIS_NONEQ_PXDB to reuse an existing download)
PX_DB = os.environ.get(
    "RADIS_NONEQ_PXDB",
    os.path.join(tempfile.gettempdir(), "radis_noneq_px_h2", "pxdb"),
)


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


def _px_xsection(T, nlte_method="L", pop_file=None):
    """PyExoCross absorption cross-section (cm2/molecule per cm-1).

    Returns (wavenumber cm-1 ascending, cross-section)."""
    kwargs = dict(
        database="ExoMol",
        molecule="H2",
        isotopologue="1H2",
        dataset="ARLR",
        read_path=PX_DB + os.sep,
        save_path=os.path.join(PX_DB, "pxcache"),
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
    return w, np.asarray(res.select(T=T, P=1.0))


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


def _save(fname, w, I):
    path = os.path.join(OUT, fname)
    np.savetxt(
        path,
        np.column_stack([w, I]),
        delimiter=",",
        fmt="%.1f,%.6e",
        header="wavenumber_cm1,xsection_cm2_molecule",
        comments="",
    )
    print(f"saved {path} ({os.path.getsize(path) / 1024:.0f} KB, {len(w)} pts)")


def main():
    _ensure_px_data()
    os.makedirs(OUT, exist_ok=True)

    # Case 1: LTE 10000 K
    w, I = _px_xsection(10000.0)
    _save("xsection_H2_BX_LTE_T10000.csv", w, I)

    # Case 2: 3-temperature non-eq (Tvib=2000, Trot=1000, Telec=10000 K)
    Tvib, Trot, Telec = 2000.0, 1000.0, 10000.0
    pop_file = _pop_file(
        Tvib, Trot, Telec, os.path.join(tempfile.gettempdir(), "radis_h2_pop.txt")
    )
    w, I = _px_xsection(Trot, nlte_method="P", pop_file=pop_file)
    _save("xsection_H2_BX_noneq_Tvib2000_Trot1000_Telec10000.csv", w, I)

    print("ALL DONE")


if __name__ == "__main__":
    main()
