# PR: 3-temperature (electronic) non-equilibrium spectra for ExoMol multi-state diatomic molecules

Stacked on `#1121` (lineshape option) ← `#1110` (Voigt) ← `#1107` (ladder).
Branch: `noneq_exomol_diatomics` (based on `origin/lineshape` @ `49f2e5d4`).

## Summary

Extend RADIS non-equilibrium spectra to **electronic** (3-temperature:
Tvib, Trot, Telec) populations for **ExoMol multi-state diatomic molecules**
(OH, H2, CH, ...), e.g. OH A–X and H2 B–X emission. The rovibrational energy
levels needed to build the populations are read from the ExoMol `.states`
file.

- `non_eq_spectrum(..., Telec=...)` now works for ExoMol diatomics when the
  databank was fetched with `load_energies=True`.
- **Error-message patch**: calling `non_eq_spectrum` without
  `load_energies=True` raises a clear `ValueError` pointing to
  `fetch_databank(..., load_energies=True)` instead of an obscure
  `NotImplementedError` from the degeneracy calculation.
- **Polyatomic guard**: `non_eq_spectrum(..., Telec=...)` on a *polyatomic*
  ExoMol molecule raises `NotImplementedError` (scope of this PR is diatomics).
- Docs: `docs/features/features.rst` no longer claims RADIS cannot handle
  electronic states other than the ground state.
- `ElectronicSpectraWarning` reworded to reflect the current validation
  status (validated against PyExoCross; was "~20% discrepancy, work in
  progress").

## Changed files

| File | Change |
|------|--------|
| `radis/lbl/factory.py` | `_count_atoms()` helper; polyatomic guard in `non_eq_spectrum`; docstring example (H2, `load_energies=True` recipe); warning reworded |
| `radis/lbl/base.py` | `ValueError` guard in `_calc_noneq_parameters` (missing `load_energies=True`); ExoMol branch in `_calc_degeneracies` (keep `.states`-file weights, skip `gs*gi` which is undefined for ExoMol diatomics) |
| `radis/lbl/loader.py` | states-file path now uses the *resolved* ExoMol DB name (fixes "default" → actual dataset name, e.g. ARLR) |
| `radis/api/exomolapi.py` | `read_def` tolerates `alpha_ref`/`n_Texp` = "None" (H2 ARLR `.def` has no default) |
| `docs/features/features.rst` | reworded stale "electronic states" limitation |
| `radis/test/lbl/test_exomol_noneq.py` | **new** — fast unit tests (no database): `_count_atoms`, polyatomic guard, diatomic guard not triggered |
| `radis/test/validation/exomol_noneq_diatomics/plot_3pane.py` | **new** — shared three-pane (linear/log/difference) comparison-plot helper, paper style |
| `radis/test/validation/exomol_noneq_diatomics/test_validation_vs_pyexocross_H2_BX.py` | **new** — H2 B–X validation vs stored PyExoCross cross-sections (**offline**: committed ExoMol test DB, **no PyExoCross install needed**), optional `plot=True` three-pane figure |
| `radis/test/validation/exomol_noneq_diatomics/test_validation_vs_pyexocross_H2_BX_data/` | **new** — 2 stored PyExoCross cross-section CSVs (0.1 cm⁻¹ grid, ~380 KB each) |
| `radis/test/validation/exomol_noneq_diatomics/make_px_reference.py` | **new** — standalone generator for the PyExoCross reference CSVs (needs PyExoCross + internet; re-run only if the PyX version or the ExoMol dataset changes) |
| `radis/test/validation/exomol_noneq_diatomics/test_validation_H2_BX_reference.py` | **new** — H2 B–X regression vs pre-calculated reference spectra (LTE 10 000 K + 3-temperature non-eq), Specair-OH pattern, optional `plot=True`, offline (committed ExoMol test DB) |
| `radis/test/validation/exomol_noneq_diatomics/test_validation_H2_BX_reference_data/` | **new** — 2 reference CSVs (wavelength_nm, radiance_W_cm2_nm_sr; 160 001 pts each) |
| `radis/test/validation/exomol_noneq_diatomics/test_validation_vs_specair_OH_AX.py` (+ `_data/`) | **moved** into the folder above (from `radis/test/validation/`); data paths updated; old `plot_diff` optional plots replaced by the shared three-pane style |
| `radis/test/files/exomol/H2/1H2/ARLR/` | **new** — local ExoMol H2 ARLR database committed for the offline H2 validation tests (`.def`, `.pf`, `.states.bz2` + `.states.hdf5`, `.trans.hdf5` window-restricted to 54 213–118 377 cm⁻¹ (688 KB), air `.broad`) |
| `.gitignore` | exceptions for the committed ExoMol test database (un-ignores the 6 files; ignores the runtime `downloads__can_be_deleted` scratch folder) |
| `.pre-commit-config.yaml` | `check-added-large-files` excludes the ExoMol test database folder (688 KB trans cache) |

## Validation

### H2 B–X vs PyExoCross (new)

Window 89300–90900 cm⁻¹ (~110–112 nm), the B–X 0–0 band (0–0 at 90,203 cm⁻¹,
110.9 nm). ExoMol H2 ARLR, 1 bar, 1 cm, pure H2, air broadening, optically
thin. Both codes compute the **absorption cross-section per molecule**
(cm²/molecule per cm⁻¹), so the curves are directly comparable in absolute
value; the tests assert on the integral ratio. The PyExoCross curves are
stored as reference files (PyExoCross 1.1.23, 0.1 cm⁻¹ grid; RADIS computed
at 0.01 cm⁻¹ and interpolated onto that grid), so PyExoCross is not required
at test time.

| Case | Peak ratio | Integral ratio |
|------|-----------|----------------|
| LTE (T = 10 000 K), PyX method 'L' | 0.9991 | 0.9996 |
| 3-temperature (Tvib=2000, Trot=1000, Telec=10000), PyX method 'P' with independently generated populations | 0.9899 | 0.9996 |
| eq-limit self-consistency: implicit vs explicit Telec at same T (10 000 K) | ratio 1.0000 | < 0.1% |

Acceptance targets (LTE < 1%, non-eq < 1–2%, eq-limit < 0.1%) all met.

Note: PyExoCross cannot reproduce RADIS electronic non-equilibrium with its
own 'T' NLTE method (its electronic population is locked to Tvib because
Evib includes Te); the comparison therefore uses PyX's 'P' (population file)
mode fed with populations generated independently from the ExoMol `.states`
file.

### OH A–X vs Specair (regression, existing pattern)

3/3 PASS, ratios essentially unchanged by the `_calc_degeneracies` refactor:
eq 400 K: 1.2280 (expected ~1.23), non-eq case 2: 1.2149 (~1.22), case 3:
1.1177 (~1.12).

## CH — dropped from this PR (MoLLIST-CH `.states` label defect)

CH (MoLLIST) is **not** validated in this PR. The level *energies* in the
MoLLIST-CH `.states` file are internally consistent — for all 53,079
transitions `E[upper] − E[lower]` reproduces the line wavenumber exactly —
but the **(state, v, J) labels attached to them are wrong**, which breaks any
(state, v)-grouped energy decomposition E = Te + Evib(v) + Erot:

- **B(²Σ⁻) is a phantom duplicate of X(²Π).** 513 of the 730 B levels have a
  near-degenerate X twin with the same (v, J) and ΔE < 10⁻² cm⁻¹ (e.g. i=1,
  B, v=0, J=1/2 at 14.276030 and i=2, X, v=0, J=1/2 at 14.276180, ΔE=1.5e-4).
  Two distinct electronic states cannot share one manifold.
- **All 147 A(²Δ) levels are labelled v=6**, spanning 14,540.7–29,986.4 cm⁻¹
  (15,446 cm⁻¹): the whole A state (several vibrational bands) collapsed onto
  a single vibrational label.
- **X(²Π) is contaminated with high-energy levels.** The X label covers
  E = 14.3–57,430 cm⁻¹, far above the X well depth, and the file has no level
  at E=0 (the true X ground level). In the transition file, *all* 53,079 lines
  have their upper level labelled X(²Π) — including the A–X, B–X and C–X bands
  whose upper levels should be A, B, C.

Reported to ExoMol upstream; CH will be added once the labels are fixed.

## Tests

All molecular-transition validation tests live in one folder,
`radis/test/validation/exomol_noneq_diatomics/` (moved from the top of
`radis/test/validation/` in this PR):

- `test_validation_vs_pyexocross_H2_BX.py` — H2 B-X vs PyExoCross.
- `test_validation_H2_BX_reference.py` + `test_validation_H2_BX_reference_data/`
  — H2 B-X reference-spectrum regression (2 CSVs, ~300 KB each).
- `test_validation_vs_specair_OH_AX.py` + `test_validation_vs_specair_OH_AX_data/`
  — OH A-X vs Specair (3 CSVs).
- `plot_3pane.py` — shared three-pane comparison-plot helper (linear / log /
  difference panes, half-column paper style, shared x-axis, power-of-10
  rescaled axes, 300-dpi PNG).

The H2 tests run **offline**: the ExoMol H2 ARLR database is committed in
`radis/test/files/exomol/H2/1H2/ARLR/` (see the `.gitignore` exceptions),
and `fetch_exomol`'s database-list lookup on exomol.com is stubbed (H2 has a
single database: ARLR). The download-path redirect is applied per test via
`monkeypatch` and restored afterwards, so it cannot leak into other tests of
the same pytest session (a leak would break later default-databank fetches,
e.g. the `HITRAN-CO2` fetch of `test_RADIS_vs_HAPI_line_broadening`). The OH
Specair test keeps `needs_connection` (OH MYTHOS is not committed).

Every test above accepts an optional `plot=True` keyword (the `__main__`
blocks use it) that saves its three-pane comparison figure to
`<tempdir>/radis_noneq_validation_plots/`.

Results (re-run after the move, all plots generated and inspected):

- Fast unit tests (`radis/test/lbl/test_exomol_noneq.py`): 3/3 PASS.
- Validation tests (`test_validation_vs_pyexocross_H2_BX.py`): 3/3 PASS
  (LTE integral ratio 0.9996, non-eq 0.9996, equilibrium limit
  1.000000; ~13 s on cached data; runs offline — committed ExoMol H2 ARLR
  test DB, stubbed exomol.com database-list lookup; PyExoCross not required
  — stored reference curves).
- RADIS subset (lbl, levels, api; default `setup.cfg` marker filter): 80
  passed, 1 failed — the failure
  (`test_vaex_and_pandas_dataframe_load_databank`) is **pre-existing**
  (fails identically on the base commit `49f2e5d4`; vaex version quirk,
  unrelated to this PR).
- Reference-spectrum regression
  (`test_validation_H2_BX_reference.py`): 2/2 PASS — integral ratio
  1.000000 for both cases, max|diff|/peak 3.3e-12 (LTE) and 9.5e-8
  (non-eq). Reference CSVs generated with the branch code.
- OH A-X vs Specair (`test_validation_vs_specair_OH_AX.py`): 3/3 PASS —
  eq ratio 1.2280 (expected ~1.23), eq/noneq self-consistency 1.0000,
  non-eq Case 2 1.2149 (~1.22) and Case 3 1.1177 (~1.12).
- ExoJAX gate (mandatory: `radis/api/exomolapi.py` modified), exojax
  2.6.1 @ 82558a1f, radis_py312: **1440 passed, 72 skipped, 54 failed,
  85 errors**. A control run on the base commit `49f2e5d4` (this PR's
  changes stashed) gives the **identical** 54 failed / 85 errors with the
  same failing test names — the failures are pre-existing on this branch
  base (ExoMol SAMPLE-database vaex `map_index` dtype issue + CO sample
  numerical references), not caused by this PR. The diff introduces **zero
  new ExoJAX failures**.

## Out of scope (per discussion)

- HITRAN/HITEMP additional features (`test_validation_vs_specair_noneqCO.py`
  not part of this PR).
- The stale cutoff-docstring drive-by fix (deliberately not included).
- CH validation (see above).
- Polyatomic ExoMol electronic non-equilibrium support (explicit `NotImplementedError`).
