---
name: radis-spectra
description: Calculate, compare and fit infrared molecular spectra with the RADIS Python package. Use when writing or debugging a script that calls radis (calc_spectrum, SpectrumFactory, Spectrum, fit_spectrum), or when choosing a line database, wstep, truncation, neighbour_lines or a slit. Not for changing the RADIS source code.
---

# Spectra with RADIS

Checked with RADIS 0.17.1.

## Calculate

```python
from radis import calc_spectrum

s = calc_spectrum(
    wmin=2135, wmax=2165, wunit="cm-1",
    species="CO", isotope="1",
    Tgas=300,             # K. Non-equilibrium: Tvib=..., Trot=... instead
    pressure=0.01,        # bar
    mole_fraction=0.01,
    path_length=10,       # cm
    databank="hitran",
    wstep="auto",
    neighbour_lines=5,    # cm-1
    verbose=False,
)
s.apply_slit(0.5, "cm-1")
w, T = s.get("transmittance", wunit="cm-1")
```

- **`wstep`** is 0.01 cm-1 by default. That is too coarse at low pressure: CO at 300 K and 10 mbar stops with an
  `AccuracyError`. RADIS stops below 1 grid point per line width and warns below 3. Use `"auto"`, or a number small
  enough to give 3 points. Do not silence the error. `"auto"` rounds the step, so it can still give an `AccuracyWarning`.
  `"auto"` is a compromise: at 10 to 50 mbar it was about 1% off the peak, even after a slit. For better, set a number
  and check that halving it changes nothing.
- **`neighbour_lines`** is 0 by default: lines just outside the range are ignored, so the edges of the spectrum are
  wrong. Set a few cm-1 (more at high pressure), or calculate a wider range and `crop` it.
- **`truncation`** is 50 cm-1 by default; keep it. `truncation=None` works only with `broadening_method="fft"`.
- **`apply_slit` uses nm by default**, even on a spectrum in cm-1. Always give the unit.
- **Names:** before the slit, only `transmittance_noslit` and `radiance_noslit` exist. `apply_slit` creates
  `transmittance` and `radiance`. `abscoeff` and `absorbance` never include the slit. `absorbance` is
  -ln(transmittance), not -log10. List them with `s.get_vars()`.
- **Wavelengths in nm are in air** by default (`medium="air"`, or `"nm_vac"` in `get`).
- **Many calculations on one range:** create one `SpectrumFactory`, load the lines once, then call `eq_spectrum` in the loop.
- **Windows:** if printing fails with `UnicodeEncodeError`, set `PYTHONUTF8=1`.

## Choose the line database

| `databank=` | Use for | Note |
|---|---|---|
| `"hitran"` | below about 700 K | No account. The first call downloads all lines of the molecule; `("hitran", "range")` gets only your range |
| `"hitemp"` | hot gas | Needs a free HITRAN account; large files. RADIS asks for the login or reads `HITRAN_EMAIL` and `HITRAN_PASSWORD`. Let the user enter them; never print them or `~/radis.json` |
| `"exomol"` | hot gas, molecules missing from HITRAN | `("exomol", "NAME")` selects a line list |
| `"geisa"` | same use as HITRAN | |
| `"kurucz"`, `"nist"` | atoms | |
| `"path/to/file.par"` | your own file, or no internet | |

RADIS stores downloads in `~/.radisdb` and lists them in `~/radis.json`.

## Compare

```python
from radis import experimental_spectrum, get_residual, plot_diff

s_exp = experimental_spectrum(w_exp, I_exp, wunit="cm-1", Iunit="mW/cm2/sr/cm-1")   # radiance
plot_diff(s_exp, s, "radiance")
get_residual(s, s_exp, "radiance", ignore_nan=True)
```

Use the same slit on both. For another quantity, use `Spectrum.from_array(w, T, "transmittance", wunit="cm-1", Iunit="")`.

## Fit

```python
from radis.tools.new_fitting import fit_spectrum

s_best, result, log = fit_spectrum(
    s_exp=s_exp.take("transmittance"),
    fit_params={"Tgas": 300},                 # start value
    bounds={"Tgas": [250, 500]},
    model=dict(
        species="CO", isotope="1", wmin=2136, wmax=2164, wunit="cm-1",
        pressure=0.01, mole_fraction=0.01, path_length=10,
        slit="0.5 cm-1", databank="hitran", wstep=0.0015,
    ),
    pipeline={"method": "leastsq", "fit_var": "transmittance"},
    verbose=False,
    show_plot=False,                          # True blocks the script
)
result.params["Tgas"].value
```

- **The fit can return the start value and look successful.** `"least_squares"` and `"lbfgsb"` stop at once when the
  residual is small in absolute value. Use `"leastsq"` or `"nelder"`, then check that the value moved
  (`log["fit_vals"]`) and that a second start value gives the same answer.
- **Ignore the printed `+/-`.** RADIS gives the minimiser one number (`data points = 1`), so the error bar means nothing.
- `model` accepts the arguments of `SpectrumFactory`, so set `wstep` there too.
- `databank` must be a name from the table: a local file gives `NotImplementedError`. For a local file, minimise it yourself:

```python
from radis import SpectrumFactory, get_residual
from scipy.optimize import minimize_scalar

sf = SpectrumFactory(
    wmin=2135, wmax=2165, wunit="cm-1", species="CO", isotope="1",
    pressure=0.01, mole_fraction=0.01, path_length=10, wstep=0.0015, verbose=False,
)
sf.load_databank(path="path/to/file.par", format="hitran")

def cost(Tgas):
    s = sf.eq_spectrum(Tgas=Tgas)
    s.apply_slit(0.5, "cm-1", verbose=False)
    return get_residual(s, s_exp, "transmittance", ignore_nan=True)

minimize_scalar(cost, bounds=(250, 500), method="bounded").x
```

## Scientific attribution

- **`s.cite()` prints the references to use.** After computing a spectrum, call `s.cite()`:
  it prints the BibTeX entries of the publications and databases that contributed to the
  calculation (algorithms, line database, partition functions, retrieval tools). The set of
  references depends on the algorithms, databases and methods used. Include the printed
  references in any scientific publication that uses the spectrum.
- **When you write a scientific script with RADIS, remind the user** to call `s.cite()` on the
  result and to include the printed references in the paper.
- **Adapting or extracting a RADIS algorithm for another package:** acknowledge RADIS and cite
  the relevant RADIS publication(s), plus the original publication describing the algorithm
  itself where applicable (it is referenced in the RADIS source code). This is scientific
  attribution; the licence (LGPL) does not itself require academic citation.

More: [examples](https://radis.readthedocs.io/en/latest/auto_examples/index.html),
[Spectrum](https://radis.readthedocs.io/en/latest/spectrum/spectrum.html),
[databases](https://radis.readthedocs.io/en/latest/lbl/lbl.html).
