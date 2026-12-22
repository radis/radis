# -*- coding: utf-8 -*-
"""
=============================================================================
Speed and accuracy: SPARSE_WAVERANGE, broadening methods, and LDM
=============================================================================

This example computes the same CO spectrum with the different numerical
options of RADIS, and compares their computation time and their accuracy
(residual with respect to a reference calculation).

Three options control the speed / accuracy trade-off:

- ``SPARSE_WAVERANGE``, a **global configuration** key of :py:data:`radis.config`
  (it can also be set in your ``radis.json`` user file):

    - ``False``: one common wavenumber grid for all lines,
    - ``"simple"``: the legacy sparse grid,
    - ``"multi_sparse_grid"``: the new multi-sparse approach (shipped default).

- ``broadening_method``, a :py:class:`~radis.lbl.factory.SpectrumFactory`
  argument:

    - ``"voigt_poly"``: Voigt profile approximated by a polynomial (fast,
      accurate),
    - ``"convolve"``: Voigt profile computed by the numerical convolution of a
      Gaussian and a Lorentzian (slowest, most exact),
    - ``"fft"``: same convolution, but calculated with a FFT (fast; cannot be
      combined with ``truncation``).

- ``optimization``, an LDM (Line Distribution Method) optimization, also a
  ``SpectrumFactory`` argument:

    - ``None``: no optimization,
    - ``"simple"``: linear LDM, distributes each line over a few grid points,
    - ``"min-RMS"``: minimized-RMS LDM.

Not all combinations are possible:

- ``"multi_sparse_grid"`` currently requires ``broadening_method="voigt_poly"``
  and ``optimization=None``,
- LDM optimizations (``optimization`` not ``None``) require
  ``SPARSE_WAVERANGE="simple"`` or ``False``,
- ``"fft"`` is only implemented with an LDM optimization, and requires
  ``truncation=None``.

The last section plots the (time, accuracy) trade-off of every configuration
and prints a summary table, so you can pick the option that suits your use
case.

.. note::

    The spectral range of this example is deliberately small so the whole run
    stays fast. On a small range the overheads dominate and the multi-sparse
    grid does not yet show its advantage: it shines on large spectral ranges
    with many lines. You can try to increase the waverange at home!

"""

import matplotlib.pyplot as plt

import radis
from radis import SpectrumFactory, get_residual, plot_diff

# SPARSE_WAVERANGE is a global configuration key: remember the user value so
# we can restore it at the end of this example.
_sparse_waverange_init = radis.config["SPARSE_WAVERANGE"]

# ---------------------------------------------------------------------------
# 1. Common calculation conditions
# ---------------------------------------------------------------------------
# A small CO spectrum keeps every configuration below a few seconds, so all
# the options can be compared in a single run.
conditions = dict(
    molecule="CO",
    wavenum_min=2000,  # cm-1
    wavenum_max=2060,
    path_length=0.1,  # cm
    mole_fraction=0.2,
    isotope=1,
    pressure=1,  # atm
    wstep=0.01,  # cm-1
    truncation=5,  # cm-1; lineshapes are computed on a truncated range
    cutoff=1e-27,
)
Tgas = 400
databank = "hitran"

# You can try with H2O (or a larger range or a higher Tgas or databank = "hitemp"): calculations will take longer but
# the conclusions stay the same.
# conditions.update(molecule="H2O", wavenum_min=2400, wavenum_max=3000)


def compute(sparse_waverange, broadening_method, optimization, name, **extra):
    """Compute the spectrum with the given options and return ``(spectrum, time)``."""
    radis.config["SPARSE_WAVERANGE"] = sparse_waverange
    kwargs = dict(conditions)
    kwargs.update(extra)
    sf = SpectrumFactory(
        broadening_method=broadening_method,
        optimization=optimization,
        **kwargs,
    )
    sf.fetch_databank(databank)
    s = sf.eq_spectrum(Tgas=Tgas)
    s.name = name
    return s, s.c["calculation_time"]


# ---------------------------------------------------------------------------
# 2. Reference spectrum: the most accurate options
# ---------------------------------------------------------------------------
# No sparse grid, Voigt computed by direct convolution of a Gaussian and a
# Lorentzian, no LDM optimization. Every other spectrum is compared to this
# one.
s_ref, t_ref = compute(
    False,
    "convolve",
    None,
    name="Reference: SPARSE_WAVERANGE=False, convolve, no optimization",
)

# ---------------------------------------------------------------------------
# 3. Compare the SPARSE_WAVERANGE options
# ---------------------------------------------------------------------------
# All three modes are run with broadening_method="voigt_poly" and
# optimization=None (the only combination compatible with the multi-sparse
# grid).
results = []

print("\n### SPARSE_WAVERANGE  (broadening_method='voigt_poly', optimization=None)")
s_multi = None
for swr in [False, "simple", "multi_sparse_grid"]:
    s, t = compute(swr, "voigt_poly", None, name=f"SPARSE_WAVERANGE={swr!r}")
    residual = get_residual(s_ref, s, var="abscoeff", normalize=True)
    results.append(
        {
            "category": "SPARSE_WAVERANGE",
            "label": str(swr),
            "time": t,
            "residual": residual,
        }
    )
    print(f"  SPARSE_WAVERANGE={swr!r:20} : {t:6.3f}s   residual={residual:.2e}")
    if swr == "multi_sparse_grid":
        s_multi = s

# The three spectra are visually indistinguishable: plot the difference
# between the reference and the new default option.
plot_diff(s_ref, s_multi, var="abscoeff", yscale="linear")
plt.title("Difference between the reference and SPARSE_WAVERANGE='multi_sparse_grid'")

# ---------------------------------------------------------------------------
# 4. Compare the broadening methods
# ---------------------------------------------------------------------------
# "convolve" and "fft" are not implemented with the multi-sparse grid, and
# "fft" is only implemented with an LDM optimization, so we fix
# SPARSE_WAVERANGE="simple" here. The non-``fft`` methods use
# optimization=None, the ``fft`` method uses optimization='simple' (it cannot
# do otherwise).
print("\n### broadening_method  (SPARSE_WAVERANGE='simple')")
for method in ["voigt_poly", "convolve", "fft"]:
    extra = {"truncation": None} if method == "fft" else {}
    optimization = "simple" if method == "fft" else None
    s, t = compute(
        "simple",
        method,
        optimization,
        name=f"broadening_method={method!r}",
        **extra,
    )
    residual = get_residual(s_ref, s, var="abscoeff", normalize=True)
    results.append(
        {
            "category": "broadening_method",
            "label": method,
            "time": t,
            "residual": residual,
        }
    )
    print(
        f"  broadening_method={method!r:12} (optimization={optimization!r}) : "
        f"{t:6.3f}s   residual={residual:.2e}"
    )

# ---------------------------------------------------------------------------
# 5. Compare the LDM optimizations
# ---------------------------------------------------------------------------
# LDM is not supported with the multi-sparse grid, so we fix
# SPARSE_WAVERANGE="simple" and broadening_method="voigt_poly".
print("\n### optimization  (SPARSE_WAVERANGE='simple', broadening_method='voigt_poly')")
for LDM in [None, "simple", "min-RMS"]:
    s, t = compute("simple", "voigt_poly", LDM, name=f"optimization={LDM!r}")
    residual = get_residual(s_ref, s, var="abscoeff", normalize=True)
    label = "None" if LDM is None else LDM
    results.append(
        {
            "category": "optimization (LDM)",
            "label": f"LDM={label}",
            "time": t,
            "residual": residual,
        }
    )
    print(f"  optimization={LDM!r:20} : {t:6.3f}s   residual={residual:.2e}")

# ---------------------------------------------------------------------------
# 6. Summary: all options on the (time, accuracy) trade-off
# ---------------------------------------------------------------------------
# One point per configuration: x = computation time, y = residual with respect
# to the reference spectrum. The colour/marker tells which knob was varied.
fig, ax = plt.subplots(figsize=(9, 6))
styles = {
    "SPARSE_WAVERANGE": dict(marker="o", color="tab:blue"),
    "broadening_method": dict(marker="s", color="tab:orange"),
    "optimization (LDM)": dict(marker="^", color="tab:green"),
}
for category, style in styles.items():
    sub = [r for r in results if r["category"] == category]
    ax.loglog(
        [r["time"] for r in sub],
        [r["residual"] for r in sub],
        linestyle="",
        markersize=10,
        label=category,
        **style,
    )
for r in results:
    ax.annotate(
        r["label"],
        (r["time"], r["residual"]),
        textcoords="offset points",
        xytext=(8, 8),
    )
ax.set_xlabel("Computation time (s)")
ax.set_ylabel("Residual (normalized L2 or abscoeff)")
ax.legend()
plt.title("Speed / accuracy trade-off of the RADIS calculation options")

# And the same numbers, as a table:
print()
print("### Summary: residual with respect to the reference spectrum")
print(
    f"Reference: SPARSE_WAVERANGE=False, broadening_method='convolve', "
    f"optimization=None ({t_ref:.3f}s)"
)
print(f"{'option':<38}{'time (s)':>10}{'residual':>12}")
for r in results:
    category = r["category"].replace(" (LDM)", "")
    print(f"{category + ' = ' + r['label']:<38}{r['time']:10.3f}{r['residual']:12.2e}")
print("* 'fft' is only implemented with an LDM optimization (here 'simple').")

# SPARSE_WAVERANGE is a global configuration key: restore the user value.
radis.config["SPARSE_WAVERANGE"] = _sparse_waverange_init
