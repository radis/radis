"""Style of the figures, and the boxes and arrows of the two schematics."""

import matplotlib.pyplot as plt

# One font for text and symbols (STIX, close to Times), 8 pt at the printed size
plt.rcParams.update(
    {
        "font.family": "STIXGeneral",
        "mathtext.fontset": "stix",
        "font.size": 8,
        "pdf.fonttype": 42,
        "axes.linewidth": 0.6,
        "lines.linewidth": 0.8,
        "legend.frameon": False,
        "xtick.direction": "in",
        "ytick.direction": "in",
        "xtick.top": True,
        "ytick.right": True,
    }
)
COLOR = {"LBL": "black", "LDM": "#c1272d", "Ladder": "#1f4e9c"}
RED, BLUE = COLOR["LDM"], COLOR["Ladder"]


# Written by AI [Claude Opus 5.6]
def page(width, height, inches):
    """Blank page, width x height units, printed with a width given in inches"""
    fig = plt.figure(figsize=(inches, inches * height / width))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set(xlim=(0, width), ylim=(0, height))
    ax.axis("off")
    return fig, ax


# Written by AI [Claude Opus 5.6]
def text(ax, x, y, s, ha="center", va="center", **kw):
    ax.text(x, y, s, ha=ha, va=va, linespacing=1.25, **kw)


# Written by AI [Claude Opus 5.6]
def box(ax, x, y, w, h, s="", color="black", lw=0.6, fill="none"):
    """Box with its lower left corner at (x, y)"""
    ax.add_patch(plt.Rectangle((x, y), w, h, fc=fill, ec=color, lw=lw))
    text(ax, x + w / 2, y + h / 2, s, color=color)


# Written by AI [Claude Opus 5.6]
def arrow(ax, *points, color="black"):
    """Arrow through a list of points"""
    x, y = zip(*points)
    ax.plot(x[:-1], y[:-1], color=color, lw=0.7, solid_joinstyle="miter")
    ax.annotate(
        "",
        points[-1],
        points[-2],
        arrowprops=dict(
            arrowstyle="-|>,head_width=0.12,head_length=0.3",
            color=color,
            lw=0.7,
            shrinkA=0,
            shrinkB=0,
        ),
    )


# Written by AI [Claude Opus 5.6]
def save(fig, name):
    for ext in ("png", "pdf", "svg"):
        fig.savefig(f"{name}.{ext}", dpi=400)
