"""Figure 3: steps of the ladder, as a PowerPoint slide where every shape, text and graph can be edited.

Graphs are computed with the code of RADIS, for a group of lines at 1 bar.
Running this script again overwrites the slide: save your own edits under another name.
"""

import re

import numpy as np
from pptx import Presentation
from pptx.chart.data import XyChartData
from pptx.dml.color import RGBColor
from pptx.enum.chart import (
    XL_AXIS_CROSSES,
    XL_CHART_TYPE,
    XL_MARKER_STYLE,
    XL_TICK_LABEL_POSITION,
    XL_TICK_MARK,
)
from pptx.enum.dml import MSO_LINE
from pptx.enum.shapes import MSO_CONNECTOR, MSO_SHAPE
from pptx.enum.text import MSO_ANCHOR, PP_ALIGN
from pptx.oxml.ns import qn
from pptx.util import Mm, Pt

from radis.lbl import ladder

FONT, BLACK, GREY, BLUE = "Times New Roman", "000000", "8C8C8C", "1F4E9C"
h, S, T, gl, gg = (
    0.01,
    30001,
    50.0,
    (0.03, 0.12),
    (0.002, 0.0025),
)  # step, points, truncation, half widths (cm-1)
b, windows = ladder.choose_grids(h, S, T, gl, gg)
grids = len(windows) - 1
shades = [
    f"{int(8 + 100 * t):02X}{int(48 + 126 * t):02X}{int(107 + 107 * t):02X}"
    for t in np.linspace(0, 1, grids)
]

prs = Presentation()
prs.slide_width, prs.slide_height = Mm(190), Mm(266)  # printed size
slide = prs.slides.add_slide(prs.slide_layouts[6])


# Written by AI [Claude Opus 5.6]
def write(
    x, y, w, h, text, size=8, color=BLACK, align="LEFT", anchor="TOP", bold=False
):
    """Text box. In text, $x_{i}$ is x in italic with index i"""
    frame = slide.shapes.add_textbox(Mm(x), Mm(y), Mm(w), Mm(h)).text_frame
    frame.margin_left = frame.margin_right = frame.margin_top = frame.margin_bottom = 0
    frame.word_wrap, frame.vertical_anchor = True, MSO_ANCHOR[anchor]
    for n, line in enumerate(text.split("\n")):
        p = frame.paragraphs[0] if n == 0 else frame.add_paragraph()
        p.alignment = PP_ALIGN[align]
        for part in re.split(r"(\$[^$]+\$)", line):
            math = part.startswith("$")
            for k, s in enumerate(
                re.split(r"_\{([^}]*)\}", part.strip("$") if math else part)
            ):
                if s:
                    run = p.add_run()
                    run.text, f = s, run.font
                    f.name, f.size, f.bold, f.italic, f.color.rgb = (
                        FONT,
                        Pt(size),
                        bold,
                        math,
                        RGBColor.from_string(color),
                    )
                    if k % 2:
                        run._r.get_or_add_rPr().set("baseline", "-25000")


# Written by AI [Claude Opus 5.6]
def box(
    x,
    y,
    w,
    h,
    title="",
    cost="",
    text="",
    text_width=None,
    color=BLACK,
    dash=False,
    bold=False,
):
    shape = slide.shapes.add_shape(MSO_SHAPE.RECTANGLE, Mm(x), Mm(y), Mm(w), Mm(h))
    shape.fill.background()
    shape.shadow.inherit = False
    shape.line.color.rgb, shape.line.width = RGBColor.from_string(color), Pt(0.6)
    if dash:
        shape.line.dash_style = MSO_LINE.DASH
    if title:
        write(x + 2, y + 1.3, w - 4, 4, title, 9)
    if cost:
        write(x + 2, y + 1.3, w - 4, 4, "Cost: " + cost, 9, BLUE, "RIGHT", bold=bold)
    if text:
        write(x + 2, y + 6, text_width or w - 4, h - 7, text)


# Written by AI [Claude Opus 5.6]
def segment(x0, y0, x1, y1, width):
    shape = slide.shapes.add_connector(
        MSO_CONNECTOR.STRAIGHT, *map(Mm, (x0, y0, x1, y1))
    )
    shape._element.remove(shape._element.find(qn("p:style")))  # no shadow
    shape.line.color.rgb, shape.line.width = RGBColor.from_string(BLACK), Pt(width)
    return shape.line


# Written by AI [Claude Opus 5.6]
def arrow(*points, width=0.75):
    """Line through a list of points, with an arrow head at the end"""
    for k, (p, q) in enumerate(zip(points, points[1:])):
        line = segment(*p, *q, width)
        if k == len(points) - 2:
            end = line._get_or_add_ln().makeelement(
                qn("a:tailEnd"), {"type": "triangle", "w": "sm", "len": "sm"}
            )
            line._get_or_add_ln().append(end)


# Written by AI [Claude Opus 5.6]
def graph(
    x,
    y,
    w,
    h,
    series,
    xlabel,
    ylabel,
    xlim,
    ylim,
    log="",
    xticks=None,
    yticks=False,
    width=0.9,
    size=4,
):
    """Native graph. series: list of (name, x, y, color, style), style is "-", "--" or "o". log: axes with a log scale"""
    data = XyChartData()
    for name, xs, ys, *_ in series:
        s = data.add_series(name)
        for p in zip(xs, ys):
            s.add_data_point(*map(float, p))
    chart = slide.shapes.add_chart(
        XL_CHART_TYPE.XY_SCATTER_LINES_NO_MARKERS, *map(Mm, (x, y, w, h)), data
    ).chart
    chart.has_legend = chart.has_title = False
    chart.font.size, chart.font.name = Pt(7), FONT
    for s, (*_, color, style) in zip(chart.plots[0].series, series):
        s.smooth, rgb = False, RGBColor.from_string(color)
        if style == "o":
            s.format.line.fill.background()
            s.marker.style, s.marker.size = XL_MARKER_STYLE.CIRCLE, size
            s.marker.format.fill.solid()
            s.marker.format.fill.fore_color.rgb = s.marker.format.line.color.rgb = rgb
        else:
            s.marker.style = XL_MARKER_STYLE.NONE
            s.format.line.color.rgb, s.format.line.width = rgb, Pt(width)
            if style != "-":
                s.format.line.dash_style = MSO_LINE.DASH
    for name, axis, label, lim in (
        ("x", chart.category_axis, xlabel, xlim),
        ("y", chart.value_axis, ylabel, ylim),
    ):
        axis.minimum_scale, axis.maximum_scale = lim
        axis.has_major_gridlines = False
        axis.major_tick_mark = XL_TICK_MARK.INSIDE
        axis.crosses = XL_AXIS_CROSSES.MINIMUM
        axis.format.line.color.rgb, axis.format.line.width = RGBColor.from_string(
            BLACK
        ), Pt(0.5)
        if label:
            run = axis.axis_title.text_frame.paragraphs[0].add_run()
            run.text, run.font.size, run.font.bold, run.font.name = (
                label,
                Pt(7),
                False,
                FONT,
            )
        if not (label and (name == "x" or yticks)):
            axis.tick_label_position, axis.major_tick_mark = (
                XL_TICK_LABEL_POSITION.NONE,
                XL_TICK_MARK.NONE,
            )
        axis.tick_labels.number_format, axis.tick_labels.number_format_is_linked = (
            "General",
            False,
        )
        if name in log:
            scaling = axis._element.find(qn("c:scaling"))
            scaling.insert(0, scaling.makeelement(qn("c:logBase"), {"val": "10"}))
    if xticks:
        chart.category_axis.major_unit = xticks


# Step 2: parts of one line shape on each grid
def shape(x, gL):
    """Line shape phi, with an area of 1"""
    wv, r, area = ladder._widths(gL, 0.002, T)
    c = 0.016 * (1 - r) * r
    return (
        np.array(
            [
                float(
                    ladder._whiting(np.float32(abs(i) / wv), *np.float32((r, c, 1 - r)))
                )
                for i in x
            ]
        )
        / area
    )


window = lambda x, w: np.array(
    [ladder._window(abs(float(i)), *map(float, w)) for i in x]
)
up = [[a, 1 / (z - a)] for a, z in windows]
x = np.geomspace(h, T, 700)
top = shape([0], 0.07)[0]
parts = []
for l in range(grids):
    for xs, style in ((x, "-"), (h * 2**l * np.arange(1, T / h / 2**l), "o")):
        y = shape(xs, 0.07) * window(xs, up[l] + up[l + 1]) / top
        parts.append(
            (f"grid {l + 1} {style}", xs[y > 1e-7], y[y > 1e-7], shades[l], style)
        )

# Step 3: first grid where kernels are used
first_kernel = {
    N: ladder._first_shared_grid(N, S, b, grids - 1, h, gl, gg)
    for N in (1000, 3000, 10000)
}
print("first grid with kernels:", first_kernel)

# Step 4b: kernels, their error, and an example with 5 lines
B = ladder.shared_kernels(h, S, T, b, grids, gl, gg)
M, (_, first, n) = B["M"][0], B["center"]
d, f = B["distances"][:M], (B["scales"][:, None] * B["center_kernels"])[:M, :n].astype(
    float
)  # distances and kernels on the fine grid
errors = [
    100 * float(ladder.shared_kernels(h, S, T, b, grids, gl, gg, 0, k)["error"])
    for k in range(1, 16)
]
points = 300
lines = [
    (0.503, 1, 0.05),
    (0.957, 0.45, 0.08),
    (1.402, 0.7, 0.04),
    (1.611, 0.9, 0.06),
    (2.408, 0.55, 0.1),
]  # position, I, gL
sticks, direct = np.zeros((M, points)), np.zeros(points)
for v, I, gL in lines:
    j = round(v / h)
    dist = j * h + d - v  # from the exact position of the line
    sticks[:, j] += (
        I * shape(dist, gL) * [window([i], w)[0] for i, w in zip(dist, B["windows"].T)]
    )
    dist = h * np.arange(points) - v
    direct += I * shape(dist, gL) * window(dist, up[b] + up[b + 1])
spectrum = sum(np.convolve(a, k)[-first : points - first] for a, k in zip(sticks, f))
print(
    "steps 4b.2 to 4b.4 against a direct sum, largest error:",
    abs(spectrum - direct).max() / direct.max(),
)

# Notation, input and groups
box(5, 4, 90, 44, color=GREY)
write(
    7, 5.3, 86, 38, "Notation (example: 1 bar, step 0.01 cm⁻¹, lines cut at 50 cm⁻¹)", 8
)
for k, (s, meaning) in enumerate(
    (
        ("N", "number of lines"),
        ("I", "intensity (linestrength) of a line: its total area"),
        ("φ", "line shape: Voigt profile (Whiting formula), with an area of 1"),
        ("S", "number of grid points in the spectral range (30,000)"),
        ("W", "number of points in one line shape, on the fine grid (10,000)"),
        ("w", "number of points in one line shape, with several grids (about 450)"),
        ("M", f"number of kernels of a group (10 to 25, here {M})"),
        ("h", "step of the fine grid"),
        ("", "Cost: number of operations. Cost 1: does not depend on $N$, $S$ or $W$"),
    )
):
    if s:
        write(8, 9.5 + 4.15 * k, 5, 4, f"${s}$")
    write(13 if s else 8, 9.5 + 4.15 * k, 81, 4, meaning, color=BLACK if s else BLUE)
box(
    103,
    4,
    82,
    12,
    "Input: $N$ lines",
    "",
    "Position $ν$, intensity $I$, widths $γ_{L}$ (Lorentz) and $γ_{G}$ (Gauss)",
)
box(
    103,
    21,
    82,
    21,
    "1. Make groups of lines with similar $γ_{G}$",
    "$N$",
    "In a group, the largest $γ_{G}$ is at most 2 times the smallest.\n$γ_{L}$ is not used to make groups.\nEach line keeps its own $γ_{L}$ and $γ_{G}$: nothing is averaged.",
)
arrow((144, 16), (144, 21)), arrow((144, 42), (144, 57))

# Steps done for each group
box(5, 51.5, 180, 177.5, color=GREY, dash=True)
write(8, 52.5, 100, 4, "Steps 2 to 4 are done for each group of lines", 9, "595959")
box(
    9,
    57,
    172,
    36,
    "2. Choose the grids, and split line shapes between them",
    "1",
    "Line center: fine grid, step $h$.\nWings: coarser and coarser grids, steps 2$h$, 4$h$, 8$h$...\n\n"
    "Each line has its own line shape. The grids, and the windows that split line shapes, are the same for all lines of the group.\n\n"
    "The parts add up to the full line shape, with a smooth end.",
    74,
)
graph(
    86,
    61,
    94,
    32,
    parts + [("line shape", x, shape(x, 0.07) / top, BLACK, "--")],
    "Distance to the line center (cm⁻¹). Dots: points of each grid",
    "φ (log scale)",
    (h, 100),
    (1e-7, 10),
    log="xy",
    size=2,
    width=0.6,
)
arrow((95, 93), (95, 97))
box(
    9,
    97,
    172,
    21,
    "3. For each grid, estimate the time of 4a and 4b with a formula, and take the faster one",
    "1",
    "4b is faster when there are many lines per grid point.\nCoarse grids have fewer points, so they are the first to use 4b.\nWith a medium number of lines, fine grids use 4a and coarse grids 4b.",
    84,
)
for r, (label, cells) in enumerate(
    [("Example, step:", [f"{2**l if l else ''}$h$" for l in range(grids)])]
    + [
        (f"{N:,} lines", ["4b" if l >= l0 else "4a" for l in range(grids)])
        for N, l0 in first_kernel.items()
    ]
):
    write(98, 103.2 + 3.5 * r, 22, 3.5, label, 7, align="RIGHT", anchor="MIDDLE")
    for l, cell in enumerate(cells):
        if r:
            c = slide.shapes.add_shape(
                MSO_SHAPE.RECTANGLE, *map(Mm, (122 + 8 * l, 103.2 + 3.5 * r, 8, 3.5))
            )
            c.shadow.inherit = False
            c.fill.solid()
            c.fill.fore_color.rgb = RGBColor.from_string(
                "D9D9D9" if cell == "4b" else "FFFFFF"
            )
            c.line.color.rgb, c.line.width = RGBColor.from_string(BLACK), Pt(0.4)
        write(
            122 + 8 * l,
            103.2 + 3.5 * r,
            8,
            3.5,
            cell,
            7,
            align="CENTER",
            anchor="MIDDLE",
        )
arrow((32, 118), (32, 123)), arrow((120, 118), (120, 123))

# 4a
box(
    9,
    123,
    47,
    70,
    "4a. Line by line",
    "$N$ × $w$",
    "For each line and each grid, compute the line shape at the points of this grid, and add it.\n\nThis is the usual line-by-line method (cost $N$ × $W$), but on several grids.",
)
t = np.linspace(-8, 8, 161)
lor = lambda x: 1 / (1 + x**2)
dots = [
    np.arange(-1.6, 1.7, 0.4),
    np.r_[-4:-1.9:0.8, 2.4:4.1:0.8],
    np.r_[-7.8:-4.5:1.6, 4.6:7.9:1.6],
]
graph(
    10,
    151,
    45,
    40,
    [("line shape", t, lor(t), BLACK, "-")]
    + [(f"grid {l + 1}", p, lor(p), shades[2 * l], "o") for l, p in enumerate(dots)],
    "Distance (in half widths)",
    "φ",
    (-8, 8),
    (0, 1.1),
    xticks=8,
)

# 4b
box(60, 123, 121, 103.5, "4b. Shared kernels")
write(
    90,
    124.4,
    89,
    4,
    "Dominant cost: $N$ × $M$ above about 10 lines per grid point, $S$ × $M$ × 100 below",
    7,
    BLUE,
    "RIGHT",
    bold=True,
)
box(
    62,
    129,
    117,
    41,
    "4b.1  Compute the $M$ kernels of the group",
    "$M$ × $w$ × 200",
    "Compute about 200 example line shapes. Their widths are regular samples between the smallest and the largest $γ_{L}$ and $γ_{G}$ of the group (they are not lines of the group).\n"
    "Choose distances to the line center $d_{1}$, $d_{2}$... one by one: always the distance where the examples are described worst. Stop when the error is below 0.04 %.\n"
    "Compute the kernels $f_{i}$, so that for all lines:\n"
    "$φ$($x$) ≈ $φ$($d_{1}$) $f_{1}$($x$) + ... + $φ$($d_{M}$) $f_{M}$($x$)",
    68,
)
k = np.arange(1, 16)
write(150, 152.2, 10, 3, "limit", 7)
graph(
    132,
    134,
    47,
    36,
    [
        ("largest error", k, errors, BLUE, "-"),
        ("points", k, errors, BLUE, "o"),
        ("limit", [0, 16], [0.04, 0.04], BLACK, "--"),
    ],
    "Number of kernels",
    "Largest error (%)",
    (0, 16),
    (0.01, 1000),
    log="y",
    xticks=4,
    yticks=True,
    size=3,
)
box(
    62,
    172.5,
    56,
    17,
    "4b.2  Heights of lines",
    "$N$ × $M$",
    "For each line, compute $M$ heights: $a_{i}$ = $I$ $φ$($d_{i}$), with its own intensity, position and widths.",
    bold=True,
)
box(
    123,
    172.5,
    56,
    17,
    "4b.3  Stick spectra",
    "$N$ × $M$",
    "One stick spectrum $A_{i}$ for each kernel. Each line adds $a_{i}$ at its closest grid point.",
    bold=True,
)
arrow((90, 170), (90, 172.5)), arrow((118, 181), (123, 181)), arrow(
    (150, 189.5), (150, 192)
)
box(
    62,
    192,
    117,
    33,
    "4b.4  Convolve each stick spectrum with its kernel, and add",
    "$S$ × $M$ × 100",
)
v = h * np.arange(points)
for r, i in enumerate((1, 6)):  # two of the kernels
    y, comb = 195.5 + 11 * r, np.array(
        [
            (h * j + e, a)
            for j in np.flatnonzero(sticks[i])
            for e, a in ((-1e-4, 0), (0, sticks[i, j]), (1e-4, 0))
        ]
    )
    comb = np.vstack([[0, 0], comb, [v[-1], 0]])
    graph(
        66,
        y - 1,
        34,
        14,
        [("sticks", *comb.T, BLACK, "-")],
        "",
        "",
        (0, 3),
        (0, 1.1 * sticks[i].max()),
    )
    graph(
        102,
        y - 1,
        24,
        14,
        [("kernel", h * (first + np.arange(n)), f[i], BLUE, "-")],
        "",
        "",
        (-0.3, 0.3),
        (1.1 * f[i].min(), 1.1 * f[i].max()),
    )
    write(63, y + 4, 5, 4, f"$A_{{{r + 1}}}$"), write(99, y + 3.5, 4, 4, "⊗", 9), write(
        125, y + 4, 5, 4, f"$f_{{{r + 1}}}$"
    )
write(63, 204.5, 5, 4, "+", 9), write(129, 204.5, 12, 4, "+ ... =", 9, align="CENTER")
graph(
    139,
    196,
    39,
    22,
    [("spectrum", v, spectrum, BLACK, "-")],
    "",
    "",
    (0, 3),
    (0, 1.1 * spectrum.max()),
)
write(
    64,
    218.3,
    113,
    6,
    "Done on each grid. A kernel has 60 points on the fine grid and about 50 on the coarser grids.\nThese grids have 2, 4, 8... times fewer points, so the total is $S$ × $M$ × (60 + 50/2 + 50/4 + ...) ≈ $S$ × $M$ × 100.",
    7,
)

# Last steps
arrow((32, 193), (32, 233)), arrow((120, 226.5), (120, 233))
box(
    9,
    233,
    172,
    14,
    "5. From the coarsest grid to the finest, interpolate and add to the next grid",
    "$S$",
    "Done once, for all groups together.",
)
for l in range(4):
    y, p = 245.4 - 2.5 * l, np.arange(0, 33, 2**l)
    segment(114, y, 162, y, 0.4)
    for q in p:
        dot = slide.shapes.add_shape(
            MSO_SHAPE.OVAL, *map(Mm, (113.65 + 1.5 * q, y - 0.35, 0.7, 0.7))
        )
        dot.shadow.inherit = False
        dot.fill.solid()
        dot.fill.fore_color.rgb = RGBColor.from_string(BLACK)
        dot.line.fill.background()
    write(
        105, y - 1.5, 7, 3, f"{2**l if l else ''}$h$", 7, align="RIGHT", anchor="MIDDLE"
    )
    for q in (8, 16, 24) if l else ():
        arrow((114 + 1.5 * q, y + 0.5), (114 + 1.5 * q, y + 2.2), width=0.5)
arrow((95, 247), (95, 251))
box(
    9,
    251,
    172,
    11.5,
    "6. Output: absorption coefficient at $S$ points, step $h$",
    "",
    "Out of equilibrium, all steps are done a second time for the emission coefficient, with the emission intensity of lines instead of $I$.",
)
prs.save("fig3_ladder_steps.pptx")
