"""Error against time of the broadening step: all methods of RADIS, with the Voigt functions of Whiting (1968) and Schreier (2019), and ten other methods, on the same lines.
python fig_codes.py out.png    190 mm wide, STIX 8 pt. Reads radis_opt.csv (RADIS) and broadening.csv (other codes). Written by AI [Claude Opus 5.6]
"""

import csv
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patheffects import withStroke

INK, MUTED, GRID, LINE = "#1f2328", "#5b626c", "#e6e8eb", "#b9bec5"
plt.rcParams.update(
    {
        "font.family": "STIXGeneral",
        "mathtext.fontset": "stix",
        "font.size": 8,
        "pdf.fonttype": 42,
        "text.color": INK,
        "axes.edgecolor": LINE,
        "axes.linewidth": 0.6,
        "axes.labelcolor": MUTED,
        "xtick.color": MUTED,
        "ytick.color": MUTED,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": True,
        "grid.color": GRID,
        "axes.axisbelow": True,
    }
)
CASES = {
    "b1": "CO$_2$, 300 K, 1 atm (104,169 lines)",
    "b2": "H$_2$O, 300 K, 1 atm (15,023 lines)",
    "co": "CO, 1000 K, 0.01 bar (3,636 lines)",
    "hit": "CO$_2$, 1000 K, 0.01 bar (1,165,550 lines)",
}
RADIS = {
    "none": ("line by line", "#7a5af8"),
    "fft": ("LDM-linear, fft", "#d9730d"),
    "linear": ("LDM-linear", "#257de0"),
    "minrms": ("LDM-min-RMS", "#b0409f"),
    "ladder": ("ladder", "#00a884"),
}
FAST = {
    "premodit_fixed": "PreMODIT",
    "hapi2_dit": "HAPI2 DIT",
    "dctr": "DCTR",
    "marfa": "MARFA",
}
DIRECT = {
    "exocross_serial_voigt": "ExoCross",
    "pyrox_full": "pyROX",
    "pyexocross_full": "PyExoCross",
    "hapi_full": "HAPI",
    "hapi2_full": "HAPI2",
    "exojax_direct": "ExoJAX direct",
}
FLOOR = 1e-6  # smaller errors are drawn here
L, R, C = "left", "right", "center"
PLACE = {  # position of the labels, in points from the mark; default: on its right
    "b1": {
        "linear": (0, 10, C),
        "minrms": (0, -16, C),
        "none": (0, 9, C),
        "ladder": (7, 4, L),
        "hapi2_dit": (-6, 0, R),
        "premodit_fixed": (6, 1, L),
        "exocross_serial_voigt": (-6, 0, R),
        "pyrox_full": (-6, 0, R),
        "pyexocross_full": (0, 28, C),
        "hapi_full": (0, 18, C),
        "hapi2_full": (0, 9, C),
    },
    "b2": {
        "linear": (0, 10, C),
        "minrms": (0, -18, C),
        "none": (0, -10, C),
        "ladder": (7, 0, L),
        "hapi2_dit": (-6, 0, R),
        "marfa": (6, 3, L),
        "premodit_fixed": (-6, 0, R),
        "exocross_serial_voigt": (-6, 0, R),
        "pyrox_full": (-6, 0, R),
        "pyexocross_full": (0, 9, C),
        "hapi2_full": (0, 9, C),
    },
    "co": {
        "linear": (7, -7, L),
        "minrms": (15, 1, L),
        "none": (0, -10, C),
        "ladder": (0, -10, C),
        "fft": (7, 5, L),
        "hapi2_dit": (0, 9, C),
        "premodit_fixed": (-6, 0, R),
        "dctr": (6, -2, L),
        "exocross_serial_voigt": (-6, 0, R),
        "pyrox_full": (-6, 0, R),
        "pyexocross_full": (0, 9, C),
        "hapi2_full": (-6, 0, R),
    },
    "hit": {
        "linear": (0, -17, C),
        "minrms": (5, 10, R),
        "fft": (8, 1, L),
        "ladder": (0, -10, C),
        "hapi2_dit": (-6, 2, R),
        "premodit_fixed": (6, -4, L),
        "marfa": (6, 3, L),
        "dctr": (6, 0, L),
        "exocross_serial_voigt": (-6, 0, R),
        "pyrox_full": (-6, 0, R),
        "hapi_full": (-6, 0, R),
        "pyexocross_full": (-3, 9, C),
        "hapi2_full": (-6, 0, R),
    },
}

with open("radis_opt.csv") as f:
    radis = {
        (r["case"], r["code"]): (float(r["best_s"]), float(r["rms_pct"]))
        for r in csv.DictReader(f)
    }
with open("broadening.csv") as f:
    others = {
        (r["case"], r["code"]): (
            float(r["broadening_s"]),
            max(float(r["rms_pct"]), FLOOR),
            r["estimated"] == "1",
        )
        for r in csv.DictReader(f)
    }


def label(ax, case, name, text, point, size=7.5, **style):
    dx, dy, ha = PLACE[case].get(name, (6, 0, L))
    link = (
        dict(arrowstyle="-", color=LINE, lw=0.6, shrinkA=0, shrinkB=0)
        if dy > 15
        else None
    )  # line to a mark that is far
    ax.annotate(
        text,
        point,
        (dx, dy),
        textcoords="offset points",
        ha=ha,
        va="center",
        fontsize=size,
        arrowprops=link,
        zorder=6,
        path_effects=[withStroke(linewidth=2, foreground="white")],
        **style,
    )


fig, axs = plt.subplots(
    2, 2, figsize=(7.48, 8.2), layout="constrained", sharex=True, sharey=True
)
drawn = 0
for ax, (case, title) in zip(axs.flat, CASES.items()):
    ax.set_title(title, loc="left", fontweight="bold", fontsize=9, pad=18)
    ax.set(xscale="log", yscale="log", xlim=(4e-3, 1e5), ylim=(4e-7, 60))
    for level in (1, 0.01):
        ax.axhline(level, color="#8f969f", lw=0.8, ls=(0, (5, 4)), zorder=1)
        ax.annotate(
            f"{level}% error",
            (1, level),
            (-2, 3),
            xycoords=("axes fraction", "data"),
            textcoords="offset points",
            ha="right",
            va="bottom",
            fontsize=7.5,
            color=MUTED,
        )
    for name, text in {**FAST, **DIRECT}.items():
        if (case, name) not in others:
            print("not run:", case, name)
            continue
        *point, estimated = others[case, name]
        color = "#9aa1aa" if name in FAST else "#444b55"
        ax.plot(
            *point,
            "D" if name in FAST else "s",
            ms=4 if name in FAST else 4.9,
            mfc="white" if estimated else color,
            mec=color,
            mew=1,
            zorder=3.5,
        )
        label(ax, case, name, text, point, color=MUTED)
        drawn += 1
    for name, (text, color) in RADIS.items():
        old, new = radis.get((case, "optold_" + name)), radis.get(
            (case, "optnew_" + name)
        )
        if new is None:
            print("not run: RADIS", case, name)
            continue
        if name != "fft":  # this one uses neither Voigt function
            ax.plot(*old, "o", ms=6.3, mfc="white", mec=color, mew=1.2, zorder=3)
            if (
                max(old[0] / new[0], new[0] / old[0], old[1] / new[1], new[1] / old[1])
                > 1.25
            ):
                ax.annotate(
                    "",
                    new,
                    old,
                    arrowprops=dict(
                        arrowstyle="->", color=color, lw=1.05, shrinkA=4, shrinkB=4
                    ),
                    zorder=3,
                )
        ax.plot(*new, "o", ms=6.3, color=color, mew=1.2, zorder=4)
        label(ax, case, name, text, new, 8, fontweight="bold", color=color)
        drawn += 1
assert drawn == 39 + 19, drawn
for ax in axs[1]:
    ax.set_xlabel("Time of the broadening step (s)")
for ax in axs[:, 0]:
    ax.annotate(
        "RMS error against the exact sum (%)",
        (0, 1),
        (0, 5),
        xycoords="axes fraction",
        textcoords="offset points",
        color=MUTED,
    )


def key(marker, color, size, empty=False):
    return plt.Line2D(
        [],
        [],
        ls="",
        marker=marker,
        ms=size,
        mfc="white" if empty else color,
        mec=color,
        mew=1.1,
    )


fig.legend(
    [
        key("o", "#257de0", 6.3, True),
        key("o", "#257de0", 6.3),
        key("D", "#9aa1aa", 4),
        key("s", "#444b55", 4.9),
        key("s", "#444b55", 4.9, True),
        key("", INK, 0),
    ],
    [
        "RADIS, Whiting (1968) Voigt function",
        "RADIS, Schreier (2019) Voigt function",
        "Other fast methods",
        "Other line-by-line codes",
        "Same, time estimated from part of the lines",
        "Times: 1 core of AWS Graviton3, 2.6 GHz, 2 GB RAM",
    ],
    loc="outside upper left",
    ncols=2,
    frameon=False,
)
fig.supxlabel(
    r"Colors: methods of RADIS (LDM-linear, fft uses neither Voigt function). Errors below 10$^{-6}$ % are drawn at 10$^{-6}$ %.",
    fontsize=7.5,
    color=MUTED,
)
fig.savefig(sys.argv[1], dpi=300)
