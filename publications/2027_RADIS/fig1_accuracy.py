"""Figure 1: same spectrum with the three methods, and error of the LDM and of the ladder."""

import methods
import numpy as np
from draw import COLOR, plt, save
from methods import factory, lbl, radis_lineshape

from radis.test.utils import setup_test_line_databases

methods.cut = 200  # cm-1: no line ends in the plotted range, where the LDM and the ladder differ by design
setup_test_line_databases()  # CO lines of HITRAN shipped with RADIS
k = {}
for name, optimization in (("LDM", "simple"), ("Ladder", "ladder")):
    sf = factory(optimization, 2000, 2300)
    sf.eq_spectrum(Tgas=700, pressure=1, mole_fraction=0.1)
    w, k[name] = radis_lineshape(sf, sf.df1)  # line shape step only
k["LBL"] = lbl(w, sf.df1[["shiftwav", "S", "hwhm_lorentz", "hwhm_gauss"]])

fig, (a, b) = plt.subplots(2, sharex=True, figsize=(3.5, 3.8), layout="constrained")
a.semilogy(w, k["LBL"], color="0.7", lw=2.2, label="LBL")
for name, style in (("LDM", "--"), ("Ladder", ":")):
    error = 100 * abs(k[name] / k["LBL"] - 1)
    plotted = error[(w > 2145) & (w < 2160)]
    a.semilogy(w, k[name], style, color=COLOR[name], label=name)
    b.semilogy(w, error, color=COLOR[name], lw=0.5)
    print(
        f"{name}: median error {np.median(plotted):.2g} %, maximum {plotted.max():.2g} %"
    )
a.set(xlim=(2145, 2160), ylim=(2e-22, 2e-17), ylabel=r"Cross section (cm$^2$)")
b.set(ylim=(1e-5, 30), xlabel=r"Wavenumber (cm$^{-1}$)", ylabel="Relative error (%)")
b.text(2147.5, 1.2, "LDM", color=COLOR["LDM"]), b.text(
    2155.9, 3.5e-2, "Ladder", color=COLOR["Ladder"]
)
a.legend(ncols=3, loc="upper center")
for ax, s in ((a, "(a)"), (b, "(b)")):
    ax.text(0.98, 0.94, s, transform=ax.transAxes, ha="right", va="top")
save(fig, "fig1_accuracy")
