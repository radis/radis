"""How shared kernels are built, one by one, from 5 Voigt profiles (same choice as _lowrank in radis/lbl/ladder.py).

Simplified: lines centered on a grid point, one grid, no scaling of the wings, no window.
"""

import sys

import matplotlib.pyplot as plt
import numpy as np

from radis.lbl.broadening import olivero_1977, whiting1968

plt.rcParams.update(
    {
        "font.family": "STIXGeneral",
        "mathtext.fontset": "stix",
        "font.size": 10,
        "axes.spines.top": False,
        "axes.spines.right": False,
    }
)
x = np.arange(0, 0.4001, 0.0025)
gL = np.geomspace(0.03, 0.12, 5)
V = (
    np.array([whiting1968(x, 2 * g, olivero_1977(2 * 0.0025, 2 * g)) for g in gL]).T
    / gL
)  # one column for each profile
V /= V.max()
shades = [plt.cm.Blues(c) for c in np.linspace(0.95, 0.4, 5)]
reds = ["#c1272d", "#e08214", "#1b7837", "#762a83"]

fig, ax = plt.subplots(3, 4, figsize=(12, 7.6), sharex=True)
rows, left = [], V.copy()
for k in range(4):
    j = int(
        np.argmax((left**2).sum(1))
    )  # distance where the 5 profiles are described worst
    rows.append(j)
    f = V @ np.linalg.pinv(
        V[rows]
    )  # kernels: weighted sums of the 5 profiles, 1 at their distance and 0 at the others
    assert np.allclose(f[rows], np.eye(k + 1), atol=1e-6)
    ax[0, k].set_title(
        f"{k + 1} kernel{'s' * (k > 0)}: add $d_{k + 1}$ = {x[j]:.4g} cm$^{{-1}}$",
        fontsize=11,
        color=reds[k],
    )
    for c in range(5):
        ax[1, k].plot(
            x,
            f @ V[rows, c],
            color=shades[c],
            lw=2.2,
            alpha=0.55,
            label="sum of kernels" if c == 1 else None,
        )
        ax[1, k].plot(
            x, V[:, c], "k--", lw=0.8, label="exact shape" if c == 1 else None
        )
    left = V - f @ V[rows]
    for c in range(5):
        ax[2, k].plot(x, 100 * left[:, c], color=shades[c], lw=1.2)
    nxt = int(np.argmax((left**2).sum(1)))
    ax[2, k].axvline(x[nxt], color=(reds + ["0.5"])[k + 1], ls=":", lw=1.4)
    top = 100 * abs(left).max()
    ax[2, k].set_ylim(-1.35 * top, 1.35 * top)
    ax[2, k].text(
        0.98,
        0.97,
        f"largest error: {top:.2g} %",
        transform=ax[2, k].transAxes,
        ha="right",
        va="top",
        bbox=dict(fc="w", ec="none", pad=1),
    )
    for i, r in enumerate(rows):
        ax[1, k].plot([x[r]] * 5, V[r], "o", color=reds[i], ms=3.5, zorder=5)
        ax[2, k].plot(x[r], 0, "o", color=reds[i], ms=5, zorder=5)
        ax[0, k].plot(x, f[:, i], color=reds[i], lw=1.4, label=f"$f_{i + 1}$")
        ax[0, k].plot(x[rows], f[rows, i], "o", mfc="w", mec=reds[i], ms=5, zorder=5)
    for i, r in enumerate(rows):
        ax[0, k].plot(x[r], 1, "o", color=reds[i], ms=6, zorder=6)
    ax[0, k].axhline(0, color="0.75", lw=0.6, zorder=0)
    ax[0, k].legend(frameon=False, ncol=2, loc="upper right", handlelength=1.2)
    ax[2, k].set_xlabel("distance to line center (cm$^{-1}$)")
    print(k + 1, "kernels, d =", x[rows], "largest error %.3g %%" % top)
ax[1, 0].set_ylabel("5 Voigt profiles")
ax[1, 0].legend(
    *[z[::-1] for z in ax[1, 0].get_legend_handles_labels()],
    frameon=False,
    loc="upper right",
)
ax[2, 0].set_ylabel("exact shape - sum of kernels\n(% of the highest peak)")
ax[0, 0].set_ylabel("kernels")
fig.tight_layout()
fig.savefig(sys.argv[1], dpi=200)
