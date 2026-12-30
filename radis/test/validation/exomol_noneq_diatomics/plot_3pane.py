# -*- coding: utf-8 -*-
"""Shared three-pane comparison plot for the ExoMol non-equilibrium
molecular-transition validation tests (H2 B-X, OH A-X).

Style decided for the paper figures (see
``comparaison_rapide_radis-px.py`` in the RADIS article figure code):
half-column figure with three stacked panes sharing the x-axis,

  1. linear scale, both curves rescaled by a power of 10,
  2. log scale,
  3. difference (first curve - second curve), linear, rescaled.

Serif font, ticks pointing in. The figure is saved as a 300-dpi PNG
(headless-safe, no ``plt.show``) and the path is returned.
"""

import os

import matplotlib.pyplot as plt
import numpy as np


def _decade(x):
    """Largest power of 10 <= x, for x > 0 (10**floor(log10(x)))."""
    if not np.isfinite(x) or x <= 0:
        return 1.0
    return 10.0 ** np.floor(np.log10(x))


def _exp10(x):
    """Exponent of a power of 10 (int(round(log10(x))))."""
    return int(round(np.log10(x)))


def plot_3pane(
    w1,
    I1,
    w2,
    I2,
    title,
    ylabel,
    fname,
    radis_label="RADIS",
    ref_label="reference",
    wmin=None,
    wmax=None,
):
    """Three-pane comparison plot (linear / log / difference).

    Parameters
    ----------
    w1, I1 : array
        First curve (e.g. RADIS), wavelength in nm (any order).
    w2, I2 : array
        Second curve (e.g. PyExoCross / Specair / reference), wavelength in
        nm (any order); interpolated onto the first curve's grid.
    title : str
        Figure title of the top pane (LaTeX math allowed).
    ylabel : str
        y-axis unit label, e.g. ``r"$\\sigma$ (cm$^2$)"`` (LaTeX math
        allowed). The linear panes display it with an automatic
        ``x10**k`` factor.
    fname : str
        Output PNG path (parent directory is created if missing).
    radis_label, ref_label : str
        Legend labels.
    wmin, wmax : float, optional
        x-axis limits (nm).

    Returns
    -------
    fname : str
        Path of the saved PNG.
    """
    w1 = np.asarray(w1, dtype=float)
    I1 = np.asarray(I1, dtype=float)
    w2 = np.asarray(w2, dtype=float)
    I2 = np.asarray(I2, dtype=float)
    o1 = np.argsort(w1)
    w1, I1 = w1[o1], I1[o1]
    o2 = np.argsort(w2)
    I2_on_1 = np.interp(w1, w2[o2], I2[o2])

    diff = I1 - I2_on_1
    peak = max(np.nanmax(I1), np.nanmax(I2_on_1))
    scale = _decade(peak)
    dmax = np.nanmax(np.abs(diff))
    diff_scale = _decade(dmax) if dmax > 0 else scale / 10.0
    k, kd = _exp10(scale), _exp10(diff_scale)

    # Professional style settings (paper figure)
    plt.rcParams.update(
        {
            "font.family": "serif",
            "font.serif": ["Times New Roman", "DejaVu Serif"],
            "axes.linewidth": 1.0,
            "xtick.direction": "in",
            "ytick.direction": "in",
            "xtick.major.size": 4,
            "ytick.major.size": 4,
        }
    )

    fig, (ax1, ax2, ax3) = plt.subplots(3, 1, figsize=(3.5, 9.5), sharex=True)
    fig.subplots_adjust(hspace=0.12, top=0.92, bottom=0.10)

    # Top pane: linear scale (rescaled by 10**k)
    ax1.plot(w1, I1 / scale, "k-", lw=1.2, label=radis_label)
    ax1.plot(w1, I2_on_1 / scale, "r-", lw=1.0, label=ref_label)
    ax1.set_ylabel(f"{ylabel} (10$^{{{k}}}$)", fontsize=10)
    ax1.legend(loc="upper right", fontsize=9, frameon=False)
    ax1.set_title(title, fontsize=10, pad=12)
    if wmin is not None:
        ax1.set_xlim(wmin, wmax)

    # Middle pane: log scale
    ax2.plot(w1, I1, "k-", lw=1.2)
    ax2.plot(w1, I2_on_1, "r--", lw=1.0)
    ax2.set_yscale("log")
    with np.errstate(invalid="ignore", divide="ignore"):
        pos = np.minimum(I1, I2_on_1)
        pos = pos[np.isfinite(pos) & (pos > 0)]
    ax2.set_ylim(pos.min() * 1e-2 if pos.size else 1e-30, peak * 1.5)
    ax2.set_ylabel(ylabel, fontsize=10)
    if wmin is not None:
        ax2.set_xlim(wmin, wmax)

    # Bottom pane: difference (linear, rescaled by 10**kd)
    ax3.plot(w1, diff / diff_scale, "k-", lw=1.0)
    ax3.axhline(0, color="gray", lw=0.8, ls=":")
    ax3.set_ylabel(rf"$\Delta$ {ylabel} (10$^{{{kd}}}$)", fontsize=10)
    ax3.set_xlabel("Wavelength (nm)", fontsize=10)
    if wmin is not None:
        ax3.set_xlim(wmin, wmax)

    for ax in (ax1, ax2, ax3):
        ax.tick_params(labelsize=9)
        ax.grid(False)

    os.makedirs(os.path.dirname(os.path.abspath(fname)), exist_ok=True)
    fig.savefig(fname, dpi=300, bbox_inches="tight")
    # plt.close(fig)
    return fname
