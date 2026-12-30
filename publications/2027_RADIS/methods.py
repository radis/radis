"""The three methods compared in the figures. Each one adds up N lines on a grid of S points."""

import numpy as np

from radis import SpectrumFactory
from radis.lbl.broadening import olivero_1977, whiting1968

step, cut = 0.01, 50  # grid step and truncation of the lines (cm-1)


# Written by AI [Claude Opus 5.6]
def lbl(w, lines):
    """LBL, the reference: compute every line at every point (N x W operations)"""
    k = np.zeros(len(w))
    x = np.arange(0, cut, step)
    for v, S, gL, gG in lines.to_numpy():
        width = olivero_1977(2 * gG, 2 * gL)
        area = 2 * np.trapezoid(whiting1968(x, 2 * gL, width), x)
        i, j = np.searchsorted(w, [v - cut, v + cut])
        k[i:j] += S / area * whiting1968(abs(w[i:j] - v), 2 * gL, width)
    return k


# Written by AI [Claude Opus 5.6]
def factory(optimization, wmin, wmax):
    """RADIS, with optimization = "simple" (LDM) or "ladder" """
    sf = SpectrumFactory(
        wmin,
        wmax,
        molecule="CO",
        isotope="1",
        wstep=step,
        truncation=cut,
        optimization=optimization,
        verbose=0,
        warnings="ignore",
    )
    sf.load_databank("HITRAN-CO-TEST")
    return sf


# Written by AI [Claude Opus 5.6]
class NoProfiler:
    start = stop = lambda self, *args: None


# Written by AI [Claude Opus 5.6]
def radis_lineshape(sf, lines):
    """Line shape step of RADIS alone: the profiler, which needs a full calculation, is switched off"""
    sf.profiler = NoProfiler()
    return sf._broaden_lines(lines)
