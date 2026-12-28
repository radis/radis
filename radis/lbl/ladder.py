# -*- coding: utf-8 -*-
"""Fast sum of Voigt lines, used with ``optimization="ladder"``.

The line shape is the one of ``broadening_method="voigt_poly"``. The aim is a relative
error of about 1e-3 or less at every wavenumber, compared to a direct sum of all lines with
the same smooth end (see below). The error is usually much smaller, but it reached 4e-3 in
tests with shared kernels and Lorentz widths spread over a factor 20 or more. The main function is :py:func:`~radis.lbl.ladder.sum_lines`.

Steps of the calculation
------------------------
The numbers are those of the RADIS paper, in preparation (2027), and of the figure in the
documentation (:ref:`Lineshape optimizations <label_lbl_lineshape_optimizations>`). The
docstring of each function says which step it does.

1. Make groups of lines with similar Gauss widths.

Steps 2 to 4 are done for each group:

2. Choose the grids, and split line shapes between them. Line centers are on a fine grid,
   wings on coarser and coarser grids, with steps ``2 h``, ``4 h``, ``8 h``...
3. For each grid, estimate the time of 4a and 4b with a formula, and take the faster one.

   4a. Line by line: compute the line shape at the points of each grid, and add it.

   4b. Shared kernels: all lines of the group share ``M`` kernels. ``M`` is not a fixed
   number: kernels are added one by one until their error is small enough (``TOL``).
   ``M`` is often between 5 and 30, and at most 48. If 48 kernels are not enough, the group
   uses 4a on all grids.

   - 4b.1 Compute the ``M`` kernels of the group.
   - 4b.2 Heights of lines: for each line, compute ``M`` heights.
   - 4b.3 Stick spectra: each line adds its heights at its closest grid point.
   - 4b.4 Convolve each stick spectrum with its kernel, and add.

5. From the coarsest grid to the finest, interpolate and add to the next grid.
6. Output.

Notation
--------
- ``N``: number of lines
- ``S``: number of grid points in the spectral range
- ``W``: number of points in one line shape, on the fine grid
- ``w``: number of points in one line shape, with several grids
- ``M``: number of kernels of a group, chosen by the code (see step 4b)
- ``h``: step of the fine grid. Grid number ``l`` has a step ``h * 2**l``
- ``gamma_L``, ``gamma_G``: Lorentz and Gauss half widths at half maximum

Difference with the other methods
---------------------------------
Lines stay at their exact position. Other methods of RADIS split each line between its two
closest grid points, which makes it a bit too wide: near line centers, results differ by up
to about 1 / n**2, with n grid points per full width (2 % for n = 7).

The area of lines is computed with a formula. Other methods of RADIS compute it on the grid.
If lines have less than about 2 grid points per full width, the area of the spectrum is not
kept, because the ladder gives the exact value at each grid point: use a smaller step.

Lines have a smooth end: they go to zero between 80 % and 100 % of the ``truncation``
distance. Other methods of RADIS cut them sharply at this distance. A sharp cut is not
physical, and it would need fine grids far from the line center.

Where the approximations come from
----------------------------------
- Line shape: [Whiting-1968]_, as in :py:func:`~radis.lbl.broadening.whiting1968`.
- Voigt width: [Olivero-1977]_, with :py:func:`~radis.lbl.broadening.olivero_1977`.
- Grids with doubling steps, interpolated once for all lines: Fomin 1995
  (doi:10.1016/0022-4073(95)00029-K).
- Convolutions shared by many lines: Tan 2013 (doi:10.1016/j.jqsrt.2013.05.036), and the
  LDM, van den Bekerom & Pannier 2021 (doi:10.1016/j.jqsrt.2020.107476).
- Choice of the kernels: similar to methods of fast summation that choose points one by
  one until the error is small enough, for instance Casenave 2014 (arXiv:1408.0210).
- The accuracy settings below and the time formula of step 3 are not from a paper. They
  were chosen with tests on random lines.

All functions of this file were written by AI [Claude Opus 5.6].
"""

from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
from math import ceil, floor, gamma, log2, pi, sin

import numba as nb
import numpy as np

from radis.lbl.broadening import CHI_SMOOTHING, olivero_1977

# Numbers of 32 bits: precise enough here, and loops are faster than with 64 bits. In the
# compiled functions, constants are also written F(...), else Numba would use 64 bits.
F = np.float32
NJ = dict(fastmath=True, cache=True, error_model="numpy", nogil=True)  # Numba options

# Accuracy settings. With these values, the relative error was below 2e-4 in tests line by
# line. With shared kernels it is usually below 1e-3, but it reached 4e-3 in a few tests,
# mostly if the Lorentz widths of a group are spread over a factor 20 or more
GRID_START = 5.0  # a grid is used from 5 of its steps away from the line center
WINDOW_RATIO = 3.0  # windows go from 0 to 1 between the distances a and 3 * a
SMOOTH_END = 0.2  # lines go smoothly to zero over the last 20 % of the truncation
CENTER_POINTS = 8.0  # at least 8 grid points per half width for line centers
TOL = 4e-4  # kernels are added until their error on example line shapes is below this
GROUP_RATIO = 2.0  # in a group, the largest gamma_G is at most 2 times the smallest

PADDING = 8  # extra points on each side of all grids, for the interpolation
NO_CHI = (0.0,) * 7  # chi factor of normal Voigt lines, see _chi
THREAD_COST = 1e7  # number of operations worth starting a thread (about 1 ms)

# Areas of the terms of the Whiting formula between -infinity and +infinity, where x is the
# distance to the line center / Voigt full width. They are exact integrals:
AREA_GAUSS = (pi / 2.772) ** 0.5  # exp(-2.772 x**2)
AREA_LORENTZ = 0.5 * pi  # 1 / (1 + 4 x**2)
AREA_EXP = 2 * gamma(1 + 1 / 2.25) * 0.4 ** (-1 / 2.25)  # exp(-0.4 x**2.25)
AREA_FRACTION = (  # 10 / (10 + x**2.25)
    2 * 10 ** (1 / 2.25) * (pi / 2.25) / sin(pi / 2.25)
)


# %% Line shape

# compiled version of the function used by the other methods
_olivero = nb.njit(inline="always", **NJ)(olivero_1977)


@nb.njit(inline="always", **NJ)
def _exp(x):
    """Fast exp(x) for x < 0, with a relative error of about 1e-5

    exp(x) = exp(x / 256)**256. The first factor is computed with its Taylor series. Below
    x = -40 the result is exp(-40), about 4e-18: small enough to be zero here. This is only
    sums and products, so the processor computes several values at once.

    Written by AI [Claude Opus 5.6]
    """
    y = max(x, F(-40)) * F(1 / 256)
    # 1 + y + y**2 / 2! + y**3 / 3! + y**4 / 4! + y**5 / 5!
    e = F(1) + y * (
        F(1) + y * (F(1 / 2) + y * (F(1 / 6) + y * (F(1 / 24) + y * F(1 / 120))))
    )
    # power 256: square 8 times. Without a loop, else the code is not as fast
    e *= e
    e *= e
    e *= e
    e *= e  # noqa
    e *= e
    e *= e
    e *= e
    e *= e  # noqa
    return e


@nb.njit(inline="always", **NJ)
def _whiting(x, ratio_L, correction, ratio_G):
    """Voigt line shape of [Whiting-1968]_, not normalized. Used in steps 4a and 4b

    Same formula as :py:func:`~radis.lbl.broadening.whiting1968`, written for one point and
    numbers of 32 bits. The original function gives the same results, but the ladder would be
    up to 3.6 times slower with it. ``test_ladder_line_shape`` checks that both are the same.

    x: distance to the line center / Voigt full width
    ratio_L: Lorentz full width / Voigt full width
    ratio_G, correction: 1 - ratio_L and 0.016 * (1 - ratio_L) * ratio_L, computed once
    for each line

    Written by AI [Claude Opus 5.6]
    """
    x2 = x * x
    x225 = x2 * np.sqrt(np.sqrt(x))  # x**2.25
    return (
        ratio_G * _exp(F(-2.772) * x2)
        + ratio_L / (F(1) + F(4) * x2)
        + correction * (_exp(F(-0.4) * x225) - F(10) / (F(10) + x225))
    )


@nb.njit(inline="always", **NJ)
def _whiting_wing(x, ratio_L, correction):
    """Same as _whiting without the exponentials (step 4a)

    Used more than 4 widths away from the line center: they are below 1e-7 of its maximum.

    Written by AI [Claude Opus 5.6]
    """
    x2 = x * x
    x225 = x2 * np.sqrt(np.sqrt(x))
    a, b = F(1) + F(4) * x2, F(10) + x225
    return (ratio_L * b - correction * F(10) * a) / (a * b)  # only one division


@nb.njit(inline="always", **NJ)
def _chi(x, i_width, chi):
    """Chi factor for CO2: it lowers the wings of a line (steps 4a and 4b)

    x: distance to the line center (cm-1). i_width: 1 / Voigt full width. ``chi`` always has
    7 numbers, because Numba needs a fixed size. It is one of:

    - NO_CHI: no chi factor. This function is not called
    - ``(1, xi, 0, 0, 0, 0, 0)``: pseudo-Lorentzian with exponent xi / Lorentzian, as in
      :py:meth:`~radis.lbl.broadening.BroadenFactory._add_CO2_chiCorrection`
    - ``(6, s1, s2, s3, b1, b2, b3)``: function of the distance only, same as
      :py:func:`~radis.lbl.broadening.chi_perrin1989` with numbers of 32 bits.

    Written by AI [Claude Opus 5.6]
    """
    if chi[0] == 1:
        xi = F(chi[1])
        y = F(2) * max(x * i_width, F(1e-6))
        center = F(0.5) * xi * np.sin(F(pi) / xi)
        return center * (F(1) + y * y) / (F(1) + np.exp(xi * np.log(y)))
    k = F(0)
    for i in range(1, 4):
        s, d = F(chi[i]), F(CHI_SMOOTHING * chi[i])
        u = min(max((x - s) * F(0.5 / (CHI_SMOOTHING * chi[i])) + F(0.5), F(0)), F(1))
        u2 = u * u
        ramp = F(2) * d * u2 * u2 * (u2 - F(3) * u + F(2.5)) + max(x - s - d, F(0))
        k += F(chi[i + 3]) * ramp
    return _exp(-min(k, F(30)))


@nb.njit(inline="always", **NJ)
def _smooth_step(u):
    """Smooth step: 0 for u <= 0, 1 for u >= 1. Used to split line shapes (step 2)

    It is the polynomial of degree 9 whose first 4 derivatives are zero at both ends, so
    that each part of a line is smooth enough to be interpolated.

    Written by AI [Claude Opus 5.6]
    """
    u = min(max(u, F(0)), F(1))
    u2 = u * u
    return (
        u2
        * u2
        * u
        * (F(126) + u * (F(-420) + u * (F(540) + u * (F(-315) + u * F(70)))))
    )


@nb.njit(inline="always", **NJ)
def _window(x, a0, i0, a1, i1):
    """Part of a line that is computed on one grid, at a distance x of its center (step 2)

    The window goes from 0 to 1 from the distance a0, over a length 1 / i0. It goes back
    to 0 from the distance a1, over a length 1 / i1.

    Written by AI [Claude Opus 5.6]
    """
    return _smooth_step((x - a0) * i0) - _smooth_step((x - a1) * i1)


@nb.njit(inline="always", **NJ)
def _widths(gamma_L, gamma_G, trunc):
    """Widths and area of a line, from its Lorentz and Gauss half widths

    The Voigt width comes from [Olivero-1977]_. The area is computed with a formula, not on
    the grid: integral of _whiting from -infinity to +infinity, minus the two tails beyond
    trunc. In the tails, the exponentials are zero and 10 / (10 + x**2.25) is replaced by
    the first two terms of its series, 10 / x**2.25 - 100 / x**4.5. This is only right far
    from the center: if trunc is less than 7 full widths, the area is integrated instead.

    Returns the Voigt full width, the ratio Lorentz / Voigt, and the area of _whiting
    between -trunc and trunc.

    Written by AI [Claude Opus 5.6]
    """
    l, g = 2 * gamma_L, 2 * gamma_G
    width = _olivero(g, l)
    ratio_L = l / width
    x = trunc / width
    correction = 0.016 * (1 - ratio_L) * ratio_L
    if x < 7:  # Simpson's rule with 65 points, except for the Lorentzian (exact)
        total = 0.0
        for i in range(65):
            y = i * x / 64
            y225 = y * y * np.sqrt(np.sqrt(y))
            weight = 1 if i in (0, 64) else 2 + 2 * (i % 2)
            total += weight * (
                (1 - ratio_L) * np.exp(-2.772 * y * y)
                + correction * (np.exp(-0.4 * y225) - 10 / (10 + y225))
            )
        area = width * (ratio_L * np.arctan(2 * x) + 2 * total * x / 64 / 3)
        return width, ratio_L, area
    x125 = x * np.sqrt(np.sqrt(x))  # x**1.25
    tails = ratio_L * (0.5 * pi - np.arctan(2 * x)) - 20 * correction * (
        1 / (1.25 * x125) - 10 / (3.5 * x125 * x125 * x)
    )
    area = width * (
        (1 - ratio_L) * AREA_GAUSS
        + ratio_L * AREA_LORENTZ
        + correction * (AREA_EXP - AREA_FRACTION)
        - tails
    )
    return width, ratio_L, area


# %% Step 2: choose the grids


@lru_cache(maxsize=256)
def choose_grids(h, S, trunc, gamma_L, gamma_G):
    """Step 2: choose the grids of a group of lines, and split line shapes between them

    The steps of the grids double, as in Fomin 1995. The smooth windows between grids are
    specific to this code.

    gamma_L, gamma_G: smallest and largest half widths of the group

    Returns:

    - center_grid: number of the grid used for line centers. It is 0, the fine grid, except
      if all lines are much larger than h
    - windows: for each grid, distances to the line center where its window starts to rise
      and where it reaches 1. The window of a grid goes down when the one of the next grid
      rises, so the windows add up to 1. The last row is the smooth end of the lines.

    Written by AI [Claude Opus 5.6]
    """
    # smallest Voigt half width, and largest Gauss half width
    smallest = olivero_1977(2 * gamma_G[0], 2 * gamma_L[0]) / 2
    largest_G = gamma_G[1]
    # the end of the lines must be smooth on the coarsest grid, and each grid must be used
    # in the spectral range
    limit = min(SMOOTH_END * trunc / 2, (S - 1) * h / (2 * WINDOW_RATIO))
    center_grid = max(0, int(floor(log2(max(smallest / (CENTER_POINTS * h), 1)))))
    while center_grid and GRID_START * h * 2.0**center_grid > limit:
        center_grid -= 1
    windows = [(-1.0, 0.0)] * (center_grid + 1)  # line center: no rise, always 1
    # add coarser grids for the wings, until the limit. They start where the Gaussian part
    # is zero: exp(-log(2) * 5.2**2) = 1e-8
    while (a := max(GRID_START * h * 2.0 ** len(windows), 5.2 * largest_G)) <= limit:
        windows.append((a, WINDOW_RATIO * a))
    return center_grid, np.array(windows + [((1 - SMOOTH_END) * trunc, trunc)])


# %% Step 3: choose between line by line and shared kernels


def _table_size(step, gamma_L, gamma_G, center):
    """Size of the table of heights made by _heights_table (step 4b.2)

    The table must be fine enough to interpolate heights. The numbers were chosen with
    accuracy tests.

    step: step of the grid. center: True if this grid has the line centers

    Returns the number of positions, and s_L and s_G: there are 2**s_L Lorentz widths and
    2**s_G Gauss widths between a width and its double.

    Written by AI [Claude Opus 5.6]
    """
    if center:
        # the Gaussian matters up to x half widths
        x = log2(max(3 * gamma_G[0] / gamma_L[0], 1)) ** 0.5
        voigt = olivero_1977(2 * gamma_G[0], 2 * gamma_L[0]) / 2
        # largest relative change of a height with the position, and with gamma_G
        d_position = max(1.4 / voigt, 1.386 * x / gamma_G[0]) * step
        d_gamma_G = 1.386 * x * x
    else:
        d_position, d_gamma_G = 2.5 / GRID_START, 0.0
    d_gamma_G = max(d_gamma_G, 1.5 * min(1, gamma_G[1] / gamma_L[0]))
    return 2 + int(d_position / 0.05), 5, max(1, ceil(log2(d_gamma_G / 0.07)))


@lru_cache(maxsize=256)
def _first_shared_grid(
    N, S, center_grid, coarsest_grid, h, gamma_L, gamma_G, threads=1
):
    """Step 3: choose the first grid where shared kernels (4b) are faster than 4a

    Coarse grids have fewer points, so they are the first to use shared kernels: finer
    grids than the result use 4a, the others use 4b. The result is ``coarsest_grid + 1`` if
    all grids use 4a.

    Times are estimates in ns. The constants were fitted on an ARM Neoverse V1 processor,
    with 1 and 16 threads and 12 to 5 million lines. On another processor the choice may
    not be the fastest.

    Written by AI [Claude Opus 5.6]
    """
    # number of points of one line: w = w_center + w_wing * number of coarser grids
    fine_step = h * 2.0**center_grid
    w_center = 2 * WINDOW_RATIO * max(2 * GRID_START, 5.2 * gamma_G[1] / fine_step)
    w_wing = 2 * (2 * WINDOW_RATIO - 1) * GRID_START
    octaves_L, octaves_G = log2(gamma_L[1] / gamma_L[0]), log2(gamma_G[1] / gamma_G[0])
    line_threads = min(threads, max(1, N // 20000))
    best = None
    for first in range(center_grid, coarsest_grid + 2):
        time = 0.0
        if first > center_grid:  # 4a on the finer grids, one thread per grid
            time = N * (23 + w_center * 12.6 + (first - center_grid) * w_wing * 3.5)
            time /= max(1, 0.95 * min(threads, first - center_grid))
        if first <= coarsest_grid:  # 4b on the other grids
            has_center = first == center_grid
            time += 2.5e6 if has_center else 0.75e6  # 4b.1: kernels
            # 4b.2 and 4b.3: heights and stick spectra
            n_position, s_L, s_G = _table_size(
                h * 2.0**first, gamma_L, gamma_G, has_center
            )
            table = n_position * (octaves_L * 2**s_L + 2) * (octaves_G * 2**s_G + 2)
            if N > 2 * table:
                time += table * 490 + N * 21.5 / line_threads
            else:
                time += N * 225 / line_threads
            for grid in range(first, coarsest_grid + 1):  # 4b.4: convolutions
                points = S / 2.0**grid
                # fraction of the grid points that have lines
                filled = 1 - np.exp(-(N if grid == first else 14 * N) / points)
                points *= filled
                center_here = grid == first and has_center
                work = (
                    points
                    * w_wing
                    * (w_center / w_wing * 3 + 0.75 if center_here else 2)
                )
                time += 5e4 + points * (267 if center_here else 20)  # move the sticks
                time += (
                    work
                    * (0.167 if filled > 0.6 else 0.713)
                    / min(threads, 4, max(1, work / THREAD_COST))
                )
        if best is None or time < best[0]:
            best = (time, first)
    return best[1]


# %% Step 4a: line by line


@nb.njit(**NJ)
def _add_line_part(out, x0, step, width, ratio_L, height, rise, fall, chi):
    """Step 4a: add a part of one line to a piece of a grid

    The points are at a distance x = abs(x0 + j * step) of the line center. The line is
    multiplied by the window of the grid, which rises between the distances ``rise`` and
    goes down between the distances ``fall``.

    Written by AI [Claude Opus 5.6]
    """
    n = len(out)
    i_width = F(1 / width)
    correction, ratio_G = F(0.016 * (1 - ratio_L) * ratio_L), F(1 - ratio_L)
    x1 = x0 + (n - 1) * step
    is_wing = min(abs(x0), abs(x1)) > 4 * width and x0 * x1 > 0
    x0, step, ratio_L, height = F(x0), F(step), F(ratio_L), F(height)
    a0, i0 = F(rise[0]), F(1 / (rise[1] - rise[0]))
    a1, i1 = F(fall[0]), F(1 / (fall[1] - fall[0]))
    if chi[0] != 0:
        for j in range(n):
            x = abs(x0 + F(j) * step)
            shape = _whiting(x * i_width, ratio_L, correction, ratio_G)
            shape *= _chi(x, i_width, chi)
            out[j] += height * shape * _window(x, a0, i0, a1, i1)
    elif is_wing:
        for j in range(n):
            x = abs(x0 + F(j) * step)
            shape = _whiting_wing(x * i_width, ratio_L, correction)
            out[j] += height * shape * _window(x, a0, i0, a1, i1)
    else:
        for j in range(n):
            x = abs(x0 + F(j) * step)
            shape = _whiting(x * i_width, ratio_L, correction, ratio_G)
            out[j] += height * shape * _window(x, a0, i0, a1, i1)


@nb.njit(**NJ)
def _line_by_line(
    position,
    intensity,
    gamma_L,
    gamma_G,
    scale,
    start,
    h,
    trunc,
    windows,
    out,
    offsets,
    length,
    chi,
    first,
    last,
):
    """Step 4a: add each line directly to grids ``first`` to ``last - 1``

    length: length of the spectral range (cm-1). Other arguments: see _add_group.

    Written by AI [Claude Opus 5.6]
    """
    for i in range(len(position)):
        width, ratio_L, area = _widths(gamma_L[i], gamma_G[i], trunc)
        height, p = intensity[i] * scale / area, position[i] - start
        for grid in range(first, last):
            o, step = out[offsets[grid] : offsets[grid + 1]], h * 2.0**grid
            # distances to the line center where this grid is used
            near, far = windows[grid, 0], min(windows[grid + 1, 1], length)
            if near <= 0:  # line center: one piece (the second one is empty)
                sides = ((p - far, p + far), (1.0, 0.0))
            else:  # left and right of the line
                sides = ((p - far, p - near), (p + near, p + far))
            for a, z in sides:
                if z < a:
                    continue
                # grid points between a and z
                j0 = max(int(ceil(a / step)) + PADDING, 0)
                j1 = min(int(floor(z / step)) + 1 + PADDING, len(o))
                if j1 > j0:
                    x0 = (j0 - PADDING) * step - p
                    _add_line_part(
                        o[j0:j1],
                        x0,
                        step,
                        width,
                        ratio_L,
                        height,
                        windows[grid],
                        windows[grid + 1],
                        chi,
                    )


# %% Step 4b.1: compute the kernels of the group


def _kernel_points(h, length, first, last, windows):
    """Step 4b.1: list the points where kernels are not zero, on grids first to last - 1

    Returns 1 if the line center is included, else 0, and a list of parts of kernels:
    (grid, number of the first point, number of points). Points are counted from the line
    center. The part with the line center comes first.

    Written by AI [Claude Opus 5.6]
    """
    center, wings = [], []
    for grid in range(first, last):
        step = h * 2.0**grid
        near = int(max(windows[grid, 0], 0) / step)
        far = int(ceil(min(windows[grid + 1, 1], length) / step)) + 1
        if near == 0:
            center.append((grid, -far, 2 * far + 1))
        else:  # left and right wings
            wings += [(grid, -far, far - near + 1), (grid, near, far - near + 1)]
    return len(center), np.array(center + wings, dtype=np.int64)


def _chebyshev(a, b, n):
    """n values between a and b, closer to each other near a and b (Chebyshev nodes)

    Used in step 4b.1: this is a good choice of samples to interpolate between them.

    Written by AI [Claude Opus 5.6]
    """
    if b - a < 1e-6:
        return np.array([0.5 * (a + b)])
    return 0.5 * (a + b) + 0.5 * (b - a) * np.cos(np.pi * (np.arange(n) + 0.5) / n)


@nb.njit(**NJ)
def _example_shapes(distances, grids, offsets, gamma_L, gamma_G, windows, trunc, chi):
    """Step 4b.1: compute examples of line shapes, used to choose the kernels

    Returns:

    - examples: one row for each distance to the grid point, one column for each example
      (one offset between line and grid point, one gamma_L and one gamma_G). Rows are
      scaled, to compare errors with the height of the line at the same distance.
    - row_scale, area_scale: these scales

    Written by AI [Claude Opus 5.6]
    """
    m, n = len(distances), len(offsets)
    examples, row_scale = np.empty((m, n), F), np.empty(m)
    par = np.empty((n, 3))
    for t in range(n):
        par[t] = _widths(gamma_L[t], gamma_G[t], trunc)
    area_scale = par[:, 2].min()
    i_width, ratio_L, height, d = (
        (1 / par[:, 0]).astype(F),
        par[:, 1].astype(F),
        (area_scale / par[:, 2]).astype(F),
        offsets.astype(F),
    )
    correction, ratio_G = F(0.016) * (F(1) - ratio_L) * ratio_L, F(1) - ratio_L
    for k in range(m):
        x0, row = F(distances[k]), examples[k]
        low, high = F(1e30), F(0)
        for t in range(n):
            y = height[t] * _whiting(
                abs(x0 - d[t]) * i_width[t], ratio_L[t], correction[t], ratio_G[t]
            )
            if chi[0] != 0:
                y *= _chi(abs(x0 - d[t]), i_width[t], chi)
            row[t] = y
            low, high = min(low, y), max(high, y)
        row_scale[k] = 1 / np.sqrt(np.float64(low) * np.float64(high))
        s = F(row_scale[k])
        a0, i0, a1, i1 = windows[grids[k]]
        for t in range(n):
            row[t] *= s * _window(abs(x0 - d[t]), a0, i0, a1, i1)
    return examples, row_scale, area_scale


@nb.njit(**NJ)
def _choose_distances(examples, tol, max_kernels):
    """Step 4b.1: choose M distances, and compute the M kernels

    M is the number of kernels. It is not fixed: kernels are added until the error on the
    examples is below tol, and at most max_kernels. ``examples`` is a table with one row for each distance and
    one column for each example of line shape. We look for a few rows (distances d_1 ...
    d_M) that are enough to rebuild all the others: the row of a distance x is
    ``f_1(x) * row(d_1) + ... + f_M(x) * row(d_M)``, where f_1 ... f_M are the kernels.

    Distances are chosen one by one. The next one is always the row with the largest
    remainder (sum of squares), once the part described by the chosen rows is removed.
    Stop when the largest error is below tol. This is a Gram-Schmidt orthogonalization with
    pivots; Casenave 2014 (arXiv:1408.0210) also chooses points one by one, for fast
    summation.

    Returns the numbers of the chosen rows, the kernels (one row per kernel), and the
    error. ``examples`` is modified.

    Written by AI [Claude Opus 5.6]
    """
    m, n = examples.shape
    # coordinates of all rows on the orthogonal directions, and triangular system
    P, A = np.empty((max_kernels, m), F), np.zeros((max_kernels, max_kernels))
    chosen, q = np.empty(max_kernels, np.int64), np.empty(n, F)
    remainder = np.empty(m, F)  # sum of squares of each row
    error = F(0)
    for i in range(m):
        s, e = F(0), F(0)
        for t in range(n):
            s += examples[i, t] * examples[i, t]
            e = max(e, abs(examples[i, t]))
        remainder[i] = s
        error = max(error, e)
    M = 0
    while M < max_kernels and error >= tol:
        j = int(np.argmax(remainder))
        if remainder[j] <= 0:
            break
        chosen[M] = j
        # q: direction of the chosen row, with a length of 1
        i_norm = F(1 / np.sqrt(remainder[j]))
        for t in range(n):
            q[t] = examples[j, t] * i_norm
        # remove from each row its part along q
        error = F(0)
        for i in range(m):
            row, s, z, e = examples[i], F(0), F(0), F(0)
            for t in range(n):
                s += row[t] * q[t]
            P[M, i] = s
            for t in range(n):
                y = row[t] - s * q[t]
                row[t] = y
                z += y * y
                e = max(e, abs(y))
            remainder[i] = z
            error = max(error, e)
        remainder[j] = F(0)
        M += 1
    # get the kernels from the chosen rows: solve a triangular system
    for i in range(M):
        for j in range(i, M):
            A[i, j] = P[i, chosen[j]]
    kernels = P[:M].copy()
    for i in range(M - 1, -1, -1):
        for j in range(i + 1, M):
            f = F(A[i, j])
            for t in range(m):
                kernels[i, t] -= f * kernels[j, t]
        f = F(1 / A[i, i])
        for t in range(m):
            kernels[i, t] *= f
    return chosen[:M].copy(), kernels, error


def _pad4(a):
    """Add rows of zeros to get a multiple of 4 rows: loops of step 4b are faster

    Written by AI [Claude Opus 5.6]
    """
    b = np.zeros(((len(a) + 3) // 4 * 4, *a.shape[1:]), a.dtype)
    b[: len(a)] = a
    return b


@lru_cache(maxsize=32)
def shared_kernels(
    h, S, trunc, first, last, gamma_L, gamma_G, chi=NO_CHI, tol=TOL, max_kernels=48
):
    """Step 4b.1: compute the kernels of grids ``first`` to ``last - 1``

    They depend on the smallest and largest widths of the group (gamma_L, gamma_G), not on
    the lines. They are kept in memory for the next calls, for instance in a fit.

    There are two sets of kernels, because wings need fewer kernels than line centers: one
    for the grid of line centers (if included), and one for all the wings.

    Returns a dictionary:

    - distances, scales, windows: chosen distances d_1 ... d_M, and what is needed to
      compute the heights of lines at these distances
    - center, center_kernels: part (grid, first point, number of points) and kernels of the
      line center. ``None`` if it is not included
    - wings, wing_kernels: parts and kernels of the wings
    - to_wings: matrix to get the stick spectra of the wings from those of the center
    - error: largest relative error on the examples of line shapes. The error of a spectrum
      can be a few times larger, because other lines are not exactly like the examples
    - M: number of kernels for the center and for the wings

    Written by AI [Claude Opus 5.6]
    """
    length = (S - 1) * h
    rises = choose_grids(h, S, trunc, gamma_L, gamma_G)[1]
    center, parts = _kernel_points(h, length, first, last, rises)
    # window of each grid: start and 1 / length of its rise, then of its fall
    rises = np.c_[rises[:, 0], 1 / (rises[:, 1] - rises[:, 0])]
    windows = np.hstack([rises[:-1], rises[1:]]).astype(F)
    # all distances where kernels are computed, and their grids
    offsets = np.concatenate([[0], np.cumsum(parts[:, 2])])
    distances = np.concatenate(
        [(j0 + np.arange(n)) * h * 2.0**grid for grid, j0, n in parts]
    )
    grids = np.repeat(parts[:, 0], parts[:, 2])
    # examples (about 200): offsets between line and grid point, gamma_L and gamma_G
    d, l, g = np.meshgrid(
        _chebyshev(-0.5, 0.5, 6 if center else 4) * h * 2.0**first,
        np.exp(_chebyshev(*np.log(gamma_L), 4 + int(log2(gamma_L[1] / gamma_L[0])))),
        np.exp(
            _chebyshev(*np.log(gamma_G), 4 + int(4 * log2(gamma_G[1] / gamma_G[0])))
        ),
        indexing="ij",
    )
    examples, row_scale, area_scale = _example_shapes(
        distances, grids, d.ravel(), l.ravel(), g.ravel(), windows, trunc, chi
    )
    # kernels of the wings
    n_center = offsets[1] if center else 0
    wing_examples = examples[n_center:].copy() if center else examples
    chosen_wings, kernels, error = _choose_distances(wing_examples, tol, max_kernels)
    kernels = _pad4((kernels / (row_scale[n_center:] * area_scale)).astype(F))
    wing_kernels = [
        _pad4(kernels[:, offsets[i] - n_center : offsets[i + 1] - n_center].T).T.copy()
        for i in range(center, len(parts))
    ]
    # kernels of the line center
    if center:
        chosen, all_kernels, center_error = _choose_distances(
            examples, tol, max_kernels
        )
        error = max(error, center_error)
        center_kernels = all_kernels[:, :n_center] / (row_scale[:n_center] * area_scale)
        center_kernels = _pad4(_pad4(center_kernels.astype(F).T).T).copy()
        # stick spectra of the wings = stick spectra of the center @ to_wings
        to_wings = np.zeros((len(center_kernels), len(kernels)), F)
        to_wings[: len(chosen), : len(chosen_wings)] = all_kernels[
            :, n_center + chosen_wings
        ]
    else:
        chosen, center_kernels, to_wings = chosen_wings, None, None
    return dict(
        distances=_pad4(distances[chosen].astype(F)),
        scales=_pad4((row_scale[chosen] * area_scale).astype(F)),
        windows=_pad4(windows[grids[chosen]]).T.copy(),
        center=parts[0] if center else None,
        center_kernels=center_kernels,
        wings=parts[center:],
        wing_kernels=wing_kernels,
        to_wings=to_wings,
        error=error,
        M=(len(chosen), len(chosen_wings)),
    )


# %% Step 4b.2: heights of lines


@nb.njit(inline="always", **NJ)
def _heights(
    out, offset, gamma_L, gamma_G, distances, scales, windows, trunc, chi, factor
):
    """Step 4b.2: heights of one line at the M chosen distances

    These heights are the weights of the line on the M kernels.

    offset: distance between the line and its grid point, so the exact position is kept.
    distances, scales, windows: see shared_kernels. factor: intensity of the line.

    Written by AI [Claude Opus 5.6]
    """
    width, ratio_L, area = _widths(gamma_L, gamma_G, trunc)
    factor, i_width, correction, ratio_G, ratio_L, offset = (
        F(factor / area),
        F(1 / width),
        F(0.016 * (1 - ratio_L) * ratio_L),
        F(1 - ratio_L),
        F(ratio_L),
        F(offset),
    )
    a0, i0, a1, i1 = windows
    for k in range(len(out)):
        x = abs(distances[k] - offset)
        out[k] = (
            scales[k]
            * factor
            * _whiting(x * i_width, ratio_L, correction, ratio_G)
            * _window(x, a0[k], i0[k], a1[k], i1[k])
        )
        if chi[0] != 0:
            out[k] *= _chi(x, i_width, chi)


def _index_of_width(x, s):
    """Number of the width x, in a list with 2**s widths between a width and its double

    The computer stores x as ``2**(e - 1023) * (1 + f)``: e is in the first bits, and the
    fraction f in the last 52 bits. ``bits >> n`` removes the last n bits, which is the same
    as ``bits // 2**n``. So ``bits >> (52 - s)`` keeps e and the first s bits of f: this
    number goes up by 1 from one width of the list to the next. It is much faster than
    computing a logarithm for each line.

    Written by AI [Claude Opus 5.6]
    """
    return int(np.array([x], dtype=np.float64).view(np.int64)[0]) >> (52 - s)


@nb.njit(inline="always", **NJ)
def _width_of_index(i, s):
    """Width number i, in a list with 2**s widths between a width and its double

    This is the inverse of _index_of_width.

    Written by AI [Claude Opus 5.6]
    """
    m = 2**s
    e = i // m
    return 2.0 ** (e - 1023) * (1 + (i - e * m) / m)


@nb.njit(**NJ)
def _heights_table(
    n_position,
    n_L,
    n_G,
    s_L,
    s_G,
    first_L,
    first_G,
    step,
    distances,
    scales,
    windows,
    trunc,
    chi,
):
    """Step 4b.2: compute heights in advance, for a set of positions and widths

    With many lines, reading this table is faster than computing the heights of each line.

    n_position, n_L, n_G: number of positions and widths. s_L, s_G, first_L, first_G: how
    widths are numbered, see _index_of_width.

    Written by AI [Claude Opus 5.6]
    """
    table = np.empty((n_G, n_L, n_position, len(distances)), F)
    for i_G in range(n_G):
        for i_L in range(n_L):
            for i in range(n_position):
                _heights(
                    table[i_G, i_L, i],
                    (i / (n_position - 1) - 0.5) * step,
                    _width_of_index(first_L + i_L, s_L),
                    _width_of_index(first_G + i_G, s_G),
                    distances,
                    scales,
                    windows,
                    trunc,
                    chi,
                    1.0,
                )
    return table


# %% Step 4b.3: stick spectra


@nb.njit(**NJ)
def _closest_points(position, start, i_step, n):
    """Step 4b.3: find the closest grid point of each line

    Returns ``row`` and ``points``. ``points`` lists the grid points that have at least one
    line. The closest grid point of line i is ``points[row[i]]``.

    Written by AI [Claude Opus 5.6]
    """
    N = len(position)
    row, last, ordered = np.empty(N, np.int32), -1, True
    for i in range(N):
        j = int(floor((position[i] - start) * i_step + 0.5))
        ordered &= j >= last
        row[i] = last = j
    points, c = np.empty(min(N, n), np.int64), 0
    if ordered:  # lines are sorted: one pass is enough
        last = -1
        for i in range(N):
            if row[i] != last:
                last = row[i]
                points[c] = last
                c += 1
            row[i] = c - 1
        return row, points[:c]
    row_of_point = np.zeros(n, np.int32)
    for i in range(N):
        row_of_point[row[i]] = 1
    for j in range(n):
        if row_of_point[j]:
            points[c] = j
            row_of_point[j] = c
            c += 1
    for i in range(N):
        row[i] = row_of_point[row[i]]
    return row, points[:c]


@nb.njit(**NJ)
def _add_sticks(
    position,
    intensity,
    gamma_L,
    gamma_G,
    scale,
    start,
    step,
    row,
    points,
    sticks,
    distances,
    scales,
    windows,
    trunc,
    chi,
):
    """Steps 4b.2 and 4b.3: compute the heights of each line, and add them to the sticks

    sticks: the M stick spectra. One row for each grid point of the list ``points``, one
    column for each kernel.

    Written by AI [Claude Opus 5.6]
    """
    heights = np.empty(len(distances), F)
    for i in range(len(position)):
        _heights(
            heights,
            position[i] - start - points[row[i]] * step,
            gamma_L[i],
            gamma_G[i],
            distances,
            scales,
            windows,
            trunc,
            chi,
            intensity[i] * scale,
        )
        o = sticks[row[i]]
        for k in range(len(heights)):
            o[k] += heights[k]


@nb.njit(**NJ)
def _add_sticks_table(
    position,
    intensity,
    gamma_L,
    gamma_G,
    scale,
    start,
    i_step,
    row,
    points,
    table,
    s_L,
    s_G,
    first_L,
    first_G,
    sticks,
):
    """Steps 4b.2 and 4b.3: same as _add_sticks, with heights interpolated in a table

    table: made by _heights_table. If ``row`` is empty, sticks has one row for each point
    of the grid.

    Written by AI [Claude Opus 5.6]
    """
    n_G, n_L, n_position, M = table.shape
    t = table.reshape(-1)
    # distance in t between two gamma_L, and between two gamma_G
    next_L = n_position * M
    next_G = n_L * next_L
    # A width is stored as bits, see _index_of_width: the first bits are its number in the
    # table, and the last ones (bits & mask) say how far it is from the next width
    bits_L, bits_G = gamma_L.view(np.int64), gamma_G.view(np.int64)
    mask_L, mask_G = 2 ** (52 - s_L) - 1, 2 ** (52 - s_G) - 1
    unit_L, unit_G = F(1 / 2 ** (52 - s_L)), F(1 / 2 ** (52 - s_G))
    last_position, all_points = F(n_position - 1), len(row) == 0
    heights = np.empty(M, F)
    for i in range(len(position)):
        # closest grid point, and position y in the table
        p = (position[i] - start) * i_step
        if all_points:
            c = int(p + 0.5)
            y = F(p - c + 0.5) * last_position
        else:
            c = row[i]
            y = F(p - points[c] + 0.5) * last_position
        i_y = min(max(int(y), 0), n_position - 2)
        # linear interpolation between 2 positions, 2 gamma_L and 2 gamma_G: 8 weights
        y -= F(i_y)
        x_L, x_G = F(bits_L[i] & mask_L) * unit_L, F(bits_G[i] & mask_G) * unit_G
        s = F(intensity[i] * scale)
        g1 = s * x_G
        g0 = s - g1
        g0l1, g1l1 = g0 * x_L, g1 * x_L
        g0l0, g1l0 = g0 - g0l1, g1 - g1l1
        w001, w011, w101, w111 = g0l0 * y, g0l1 * y, g1l0 * y, g1l1 * y
        w000, w010, w100, w110 = g0l0 - w001, g0l1 - w011, g1l0 - w101, g1l1 - w111
        j = (
            ((bits_G[i] >> (52 - s_G)) - first_G) * next_G
            + ((bits_L[i] >> (52 - s_L)) - first_L) * next_L
            + i_y * M
        )
        t00, t01 = t[j : j + 2 * M], t[j + next_L : j + next_L + 2 * M]
        j += next_G
        t10, t11 = t[j : j + 2 * M], t[j + next_L : j + next_L + 2 * M]
        for k in range(M):
            heights[k] = (
                (w000 * t00[k] + w001 * t00[k + M])
                + (w010 * t01[k] + w011 * t01[k + M])
            ) + (
                (w100 * t10[k] + w101 * t10[k + M])
                + (w110 * t11[k] + w111 * t11[k + M])
            )
        o = sticks[c]
        for k in range(M):
            o[k] += heights[k]


# Interpolation in the middle of 8 points: weights of the points at a distance of 0.5, 1.5,
# 2.5 and 3.5 steps. This is the polynomial of degree 7 that goes through the 8 points
# (Lagrange interpolation)
MIDPOINT_WEIGHTS = np.array([1225.0, -245.0, 49.0, -5.0], F) / F(2048)


@nb.njit(**NJ)
def _coarsen(sticks, points, n2):
    """Step 4b.3: move the sticks to the next grid, which has a step twice as large

    So the heights of lines are computed only once, for the first grid of step 4b. One
    point out of two is also a point of the next grid: its stick does not change. The other
    points are in the middle of two points of the next grid: their stick is split between
    the 8 closest points, with the weights of the interpolation. This is the transpose of
    _refine.

    sticks, points: see _add_sticks. n2: number of points of the next grid
    Returns the sticks and points of the next grid.

    Written by AI [Claude Opus 5.6]
    """
    M, half = sticks.shape[1], 4  # 4 points on each side
    size = min(n2, len(points) * 2 * half)
    sticks2, points2 = np.zeros((size, M), F), np.empty(size, np.int64)
    n, last = 0, -1  # number of points in the list points2, and last one
    for i in range(len(points)):
        # point j of this grid is at the point j2 of the next one, or just after it
        j = points[i] + PADDING
        j2 = j // 2
        a, z = max(j2 - half + 1, 0), min(j2 + half, n2 - 1)
        for p in range(max(a, last + 1), z + 1):  # add new points to the list
            points2[n] = p
            n += 1
            last = p
        base = n - 1 - last  # points a to last follow each other: p is in row base + p
        stick = sticks[i]
        if j % 2 == 0:  # same position on both grids
            o = sticks2[base + j2]
            for k in range(M):
                o[k] += stick[k]
        else:
            for m in range(half):
                for p in (j2 - m, j2 + 1 + m):  # on the left and on the right
                    if 0 <= p < n2:
                        o = sticks2[base + p]
                        for k in range(M):
                            o[k] += MIDPOINT_WEIGHTS[m] * stick[k]
    return sticks2[:n], points2[:n]


# %% Step 4b.4: convolve each stick spectrum with its kernel, and add


@nb.njit(**NJ)
def _convolve_few_sticks(sticks, points, out, kernels, j0):
    """Step 4b.4, when few grid points have lines: add the kernels around each stick

    j0: first point of the kernels, counted from the line center

    Written by AI [Claude Opus 5.6]
    """
    M, size = kernels.shape
    n = len(out)
    for c in range(len(points)):
        start = points[c] + j0
        a, z = max(0, -start), min(size, n - start)  # part of the kernels inside out
        if z <= a:
            continue
        o = out[start + a : start + z]
        for k in range(0, M, 4):  # 4 kernels at once: faster
            f0, f1, f2, f3 = (
                kernels[k, a:z],
                kernels[k + 1, a:z],
                kernels[k + 2, a:z],
                kernels[k + 3, a:z],
            )
            s0, s1, s2, s3 = (
                sticks[c, k],
                sticks[c, k + 1],
                sticks[c, k + 2],
                sticks[c, k + 3],
            )
            for i in range(z - a):
                o[i] += s0 * f0[i] + s1 * f1[i] + s2 * f2[i] + s3 * f3[i]


@nb.njit(**NJ)
def _without_gaps(sticks, points, first, n):
    """Step 4b.4: copy the sticks to a table with all grid points, for _convolve_many_sticks

    Returns one row for each kernel, one column for each of the n grid points from
    ``first``, and 3 columns of zeros on each side.

    Written by AI [Claude Opus 5.6]
    """
    M = sticks.shape[1]
    full = np.zeros((M, n + 6), F)
    for c in range(len(points)):
        j = points[c] - first + 3
        for k in range(M):
            full[k, j] = sticks[c, k]
    return full


@nb.njit(**NJ)
def _convolve_many_sticks(sticks, out, kernels, j0):
    """Step 4b.4, when most grid points have lines: usual convolution

    The result is the same as a sum of ``np.convolve(sticks[k], kernels[k])``. It is faster
    because it works with blocks that stay in the cache of the processor, and adds 2
    kernels and 4 points of each kernel at once.

    sticks: made by _without_gaps
    j0: point of out for the first value of sticks and of kernels

    Written by AI [Claude Opus 5.6]
    """
    M, size = kernels.shape
    n_sticks, n, block = sticks.shape[1], len(out), 512
    for start in range(0, n, block):
        for m in range(0, size, 4):  # points m to m + 3 of the kernels
            a = max(start, j0 + m + 3)
            z = min(start + block, n, n_sticks + j0 + m)
            if z <= a:
                continue
            o, first, length = out[a:z], a - j0 - m - 3, z - a
            for k in range(0, M, 2):  # kernels k and k + 1
                x = sticks[k, first : first + length + 3]
                y = sticks[k + 1, first : first + length + 3]
                f0, f1, f2, f3 = (
                    kernels[k, m],
                    kernels[k, m + 1],
                    kernels[k, m + 2],
                    kernels[k, m + 3],
                )
                g0, g1, g2, g3 = (
                    kernels[k + 1, m],
                    kernels[k + 1, m + 1],
                    kernels[k + 1, m + 2],
                    kernels[k + 1, m + 3],
                )
                for i in range(length):
                    o[i] += (
                        f0 * x[i + 3]
                        + f1 * x[i + 2]
                        + f2 * x[i + 1]
                        + f3 * x[i]
                        + g0 * y[i + 3]
                        + g1 * y[i + 2]
                        + g2 * y[i + 1]
                        + g3 * y[i]
                    )


class _Pool:
    """Run functions in several threads, or directly if there is only one

    Written by AI [Claude Opus 5.6]
    """

    def __init__(self, n):
        """n: number of threads

        Written by AI [Claude Opus 5.6]
        """
        self.n, self.jobs = n, []
        self.pool = ThreadPoolExecutor(n) if n > 1 else None

    def do(self, f, *args):
        """Run f in a thread

        Written by AI [Claude Opus 5.6]
        """
        if self.pool:
            self.jobs.append(self.pool.submit(f, *args))
        else:
            f(*args)

    def wait(self):
        """Wait until all threads are done. Errors are raised here

        Written by AI [Claude Opus 5.6]
        """
        for j in self.jobs:
            j.result()
        self.jobs = []

    def close(self):
        """Stop the threads

        Written by AI [Claude Opus 5.6]
        """
        if self.pool:
            self.pool.shutdown()


def _convolve(pool, sticks, points, jobs):
    """Step 4b.4: convolve the stick spectra with their kernels, with the faster method

    jobs: list of (output grid, kernels, first point of the kernels)

    Written by AI [Claude Opus 5.6]
    """
    first, length = points[0], points[-1] - points[0] + 1
    many = len(points) > 0.6 * length and len(points) > 50
    if many:
        full = _without_gaps(sticks, points, first, length)
    for out, kernels, j0 in jobs:
        n = min(pool.n, max(1, int(len(points) * kernels.size / THREAD_COST)))
        cuts = np.linspace(0, len(out), n + 1).astype(int)
        for a, z in zip(cuts[:-1], cuts[1:]):  # one piece of the output per thread
            if many:
                args = full, out[a:z], kernels, j0 + first - 3 - a
                task = _convolve_many_sticks, *args
            else:  # only the sticks that reach this piece
                c0 = np.searchsorted(points, a - j0 - kernels.shape[1])
                c1 = np.searchsorted(points, z - j0 + 1)
                args = sticks[c0:c1], points[c0:c1], out[a:z], kernels, j0 - a
                task = _convolve_few_sticks, *args
            if n > 1:
                pool.do(*task)
            else:
                task[0](*args)
        pool.wait()  # the next job may add to the same points (left and right wings)


def _add_with_kernels(
    pool,
    lines,
    scale,
    limits_L,
    limits_G,
    start,
    h,
    trunc,
    chi,
    first,
    last,
    kernels,
    grids,
):
    """Step 4b: add all lines of a group to grids first to last - 1, with shared kernels

    lines: positions, intensities, gamma_L, gamma_G. limits_L, limits_G: smallest and
    largest widths. kernels: made by shared_kernels. grids: see _add_group.

    Written by AI [Claude Opus 5.6]
    """
    out, offsets, sizes = grids
    step = h * 2.0**first
    start = start - PADDING * step
    N, M = len(lines[0]), len(kernels["distances"])
    at_distances = (
        kernels["distances"],
        kernels["scales"],
        kernels["windows"],
        trunc,
        chi,
    )
    # 4b.2: with many lines, compute a table of heights
    has_center = kernels["center"] is not None
    n_position, s_L, s_G = _table_size(step, limits_L, limits_G, has_center)
    first_L = _index_of_width(limits_L[0], s_L)
    first_G = _index_of_width(limits_G[0], s_G)
    n_L = _index_of_width(limits_L[1], s_L) - first_L + 2
    n_G = _index_of_width(limits_G[1], s_G) - first_G + 2
    use_table = N > 2 * n_position * n_L * n_G
    if use_table:
        table = _heights_table(
            n_position, n_L, n_G, s_L, s_G, first_L, first_G, step, *at_distances
        )
    # 4b.3: closest grid point of each line
    if use_table and N > sizes[first] / 4:  # most points have lines: use all of them
        row, points = np.empty(0, np.int32), np.arange(sizes[first])
    else:
        row, points = _closest_points(lines[0], start, 1 / step, sizes[first])
    # 4b.2 and 4b.3: heights and stick spectra. Each thread has its own sticks
    n = min(pool.n, max(1, N // 20000))
    all_sticks = [np.zeros((len(points), M), F) for _ in range(n)]
    cuts = np.linspace(0, N, n + 1).astype(int)
    for sticks, a, z in zip(all_sticks, cuts[:-1], cuts[1:]):
        some = [x[a:z] for x in lines]
        if use_table:
            how = table, s_L, s_G, first_L, first_G, sticks
            args = *some, scale, start, 1 / step, row[a:z], points, *how
            pool.do(_add_sticks_table, *args)
        else:
            args = *some, scale, start, step, row[a:z], points, sticks, *at_distances
            pool.do(_add_sticks, *args)
    pool.wait()
    sticks = all_sticks[0]
    for x in all_sticks[1:]:
        sticks += x
    # 4b.4: convolutions, first for the grid with line centers
    if has_center:
        grid, j0, _ = kernels["center"]
        o = out[offsets[grid] : offsets[grid + 1]]
        _convolve(pool, sticks, points, [(o, kernels["center_kernels"], j0)])
        sticks = sticks @ kernels["to_wings"]
    for grid in range(first, last):  # then for the wings, on each grid
        if grid > first:
            sticks, points = _coarsen(sticks, points, sizes[grid])
        o = out[offsets[grid] : offsets[grid + 1]]
        jobs = [
            (o, wing_kernels, j0)
            for (g, j0, _), wing_kernels in zip(
                kernels["wings"], kernels["wing_kernels"]
            )
            if g == grid
        ]
        _convolve(pool, sticks, points, jobs)


# %% Step 5: from the coarsest grid to the finest


@nb.njit(**NJ)
def _refine(coarse, fine):
    """Step 5: interpolate a grid on the next finer grid, and add it. Uses 8 points

    One pass for all lines, as in Fomin 1995.

    Written by AI [Claude Opus 5.6]
    """
    w0, w1, w2, w3 = MIDPOINT_WEIGHTS
    # point 2 * i of the fine grid is the point i + o of the coarse one
    o = PADDING // 2
    n = min(len(fine) // 2, len(coarse) - o - 4)
    a0, a1, a2, a3, a4, a5, a6, a7 = (  # the 8 points around the point 2 * i + 1
        coarse[o - 3 : o - 3 + n],
        coarse[o - 2 : o - 2 + n],
        coarse[o - 1 : o - 1 + n],
        coarse[o : o + n],
        coarse[o + 1 : o + 1 + n],
        coarse[o + 2 : o + 2 + n],
        coarse[o + 3 : o + 3 + n],
        coarse[o + 4 : o + 4 + n],
    )
    for i in range(n):
        fine[2 * i] += a3[i]  # this point is on both grids
        fine[2 * i + 1] += (
            w0 * (a3[i] + a4[i])
            + w1 * (a2[i] + a5[i])
            + w2 * (a1[i] + a6[i])
            + w3 * (a0[i] + a7[i])
        )


# %% All steps


SAFE = dict(NJ, fastmath={"reassoc", "nsz"})  # "fastmath=True" would ignore NaNs


@nb.njit(**SAFE)
def _total(position, intensity, gamma_L, gamma_G):
    """Sum of all numbers. It is NaN or infinite if one of them is

    Written by AI [Claude Opus 5.6]
    """
    z = 0.0
    for i in range(len(intensity)):
        z += position[i] + intensity[i] + gamma_L[i] + gamma_G[i]
    return z


@nb.njit(**NJ)
def _minmax(position, intensity, gamma_L, gamma_G):
    """Smallest and largest values of the positions, intensities and widths

    Smallest values have a minus sign, so that all values are maxima.

    Written by AI [Claude Opus 5.6]
    """
    s, l0, l1, g0, g1, p0, p1 = 0.0, np.inf, 0.0, np.inf, 0.0, np.inf, -np.inf
    for i in range(len(intensity)):
        p0, p1 = min(p0, position[i]), max(p1, position[i])
        s = max(s, abs(intensity[i]))
        l0, l1 = min(l0, gamma_L[i]), max(l1, gamma_L[i])
        g0, g1 = min(g0, gamma_G[i]), max(g1, gamma_G[i])
    return np.array([-p0, p1, s, -l0, l1, -g0, g1])


@nb.njit(**SAFE)
def _ranges(position, intensity, gamma_L, gamma_G):
    """Check that all numbers are finite, and find their smallest and largest values

    Returns: True if all numbers are finite, smallest and largest position, largest
    intensity, smallest and largest gamma_L, smallest and largest gamma_G.

    Written by AI [Claude Opus 5.6]
    """
    z, m = 0.0, np.full(7, -np.inf)
    for i in range(0, len(intensity), 1024):  # blocks that stay in cache
        j = i + 1024
        a = position[i:j], intensity[i:j], gamma_L[i:j], gamma_G[i:j]
        z += _total(*a)
        m = np.maximum(m, _minmax(*a))
    return np.isfinite(z), -m[0], m[1], m[2], -m[3], m[4], -m[5], m[6]


def _layout(S, n_grids):
    """Number of points of each grid, and where each grid starts in the output array

    Grid number l has one point out of 2**l of the fine grid, enough points to reach its
    last point, and PADDING points on each side.

    Written by AI [Claude Opus 5.6]
    """
    sizes = [(S - 1 + 2**l - 1) // 2**l + 1 + 2 * PADDING for l in range(n_grids)]
    return sizes, np.concatenate([[0], np.cumsum(sizes)])


def _round_out(limits, n):
    """Make a range a bit wider, so that kernels are reused if widths change a little

    limits: smallest and largest width. They are rounded to a power of 2**(1 / n).

    Written by AI [Claude Opus 5.6]
    """
    return (
        2.0 ** (floor(n * log2(limits[0]) + 1e-9) / n),
        2.0 ** (ceil(n * log2(limits[1]) - 1e-9) / n),
    )


def _add_group(
    pool,
    lines,
    scale,
    limits_L,
    limits_G,
    start,
    h,
    S,
    trunc,
    grids,
    first_shared_grid,
    info,
    chi,
):
    """Steps 2 to 4: add a group of lines to all grids

    lines: positions, intensities, gamma_L, gamma_G. scale: intensities are multiplied by
    this number. limits_L, limits_G: smallest and largest widths of the group. grids:
    output array with all grids, where each grid starts in it, and their numbers of points.
    Other arguments: see sum_lines.

    Returns the number of the coarsest grid used.

    Written by AI [Claude Opus 5.6]
    """
    N = len(lines[0])
    out, offsets, _ = grids
    # very small Lorentz widths, e.g. missing coefficients: the line is a Gaussian
    if limits_L[0] < 1e-7 * limits_G[1]:
        gamma_L = np.maximum(lines[2], 1e-7 * limits_G[1])
        lines = lines[0], lines[1], gamma_L, lines[3]
        limits_L = gamma_L.min(), gamma_L.max()
    # kernels are made for a range of widths a bit wider than needed, to use them again. Not
    # with many lines: computing kernels takes no time, and a small range needs fewer of them
    wide_L, wide_G = tuple(limits_L), tuple(limits_G)
    if N < 1e6:
        wide_L, wide_G = _round_out(limits_L, 4), _round_out(limits_G, 16)

    # Step 2: choose the grids, and the windows that split line shapes
    center_grid, windows = choose_grids(h, S, trunc, wide_L, wide_G)
    coarsest_grid = len(windows) - 2

    # Step 3: finer grids than first_shared_grid use 4a, the others use 4b
    if first_shared_grid is None:
        first_shared_grid = _first_shared_grid(
            N, S, center_grid, coarsest_grid, h, wide_L, wide_G, pool.n
        )
    first = min(max(first_shared_grid, center_grid), coarsest_grid + 1)
    last = coarsest_grid + 1

    # Step 4b.1: kernels
    kernels = None
    if first <= coarsest_grid:
        kernels = shared_kernels(h, S, trunc, first, last, wide_L, wide_G, chi)
        # not accurate enough with 48 kernels, because widths are too different (e.g. some
        # lines have no Lorentz width): use 4a on all grids
        if kernels["error"] >= TOL:
            first, kernels = last, None

    # Step 4a: line by line. With several threads, one thread for each grid
    if first > center_grid:
        if pool.n > 1:
            tasks = [(grid, grid + 1) for grid in range(center_grid, first)]
        else:
            tasks = [(center_grid, first)]
        for a, z in tasks:
            where = start, h, trunc, windows, out, offsets, (S - 1) * h, chi
            pool.do(_line_by_line, *lines, scale, *where, a, z)
        pool.wait()

    # Steps 4b.2 to 4b.4: shared kernels
    if kernels:
        limits = limits_L, limits_G
        _add_with_kernels(
            pool,
            lines,
            scale,
            *limits,
            start,
            h,
            trunc,
            chi,
            first,
            last,
            kernels,
            grids,
        )
    if info is not None:
        info.append(
            dict(
                lines=N,
                center_grid=center_grid,
                first_shared_grid=first,
                coarsest_grid=coarsest_grid,
                M=kernels["M"] if kernels else None,
            )
        )
    return coarsest_grid


def sum_lines(
    position,
    intensity,
    gamma_L,
    gamma_G,
    start,
    h,
    S,
    trunc=None,
    first_shared_grid=None,
    threads=None,
    info=None,
    chi=(),
):
    """Sum of Voigt lines on the grid ``start + h * arange(S)``: steps 1 to 6

    This is the main function of this file. The steps are described at the top of the file.

    Written by AI [Claude Opus 5.6]

    Parameters
    ----------
    position, intensity: arrays (float64, size N)
        positions (cm-1) and intensities of the lines. The intensity is the area of a line.
    gamma_L, gamma_G: arrays (float64, size N)
        Lorentz and Gauss half widths at half maximum (cm-1)
    start, h, S: float, float, int
        first point (cm-1), step (cm-1) and number of points of the grid
    trunc: float
        truncation (cm-1): lines are zero from this distance of their center. They go
        smoothly to zero over the last 20 %. Default ``None``: lines are not cut in the
        spectral range.

    Other Parameters
    ----------------
    first_shared_grid: int
        number of the first grid that uses shared kernels (step 4b). Finer grids are
        computed line by line (step 4a). 0 is the fine grid. A number larger than the one
        of the coarsest grid means line by line everywhere. Default ``None``: the code
        estimates the time of each choice and takes the fastest one (step 3). This is
        only useful for tests.
    threads: int
        number of threads. Default ``None``: the number of threads of Numba. Only one
        thread is used for 2000 lines or less.
    info: list
        the choices made for each group of lines are added to this list. Default ``None``:
        they are not returned.
    chi: tuple
        chi factor of the far wings, for CO2. Default ``()``: normal Voigt lines. ``(xi,)``:
        exponent of the wings, see :py:func:`~radis.lbl.broadening.get_xiFactor`. 6 numbers:
        function of the distance, see :py:func:`~radis.lbl.broadening.get_chi_perrin1989`.

    Returns
    -------
    array (float64, size S)
    """
    # %% Check inputs
    lines = tuple(
        np.ascontiguousarray(x, dtype=np.float64)
        for x in (position, intensity, gamma_L, gamma_G)
    )
    if len(position) == 0:
        return np.zeros(S)
    finite, p_min, p_max, max_intensity, *limits = _ranges(*lines)
    if not finite:
        raise ValueError(
            "Line positions, intensities and widths must be finite numbers"
        )
    G_min, G_max = limits[2:]
    if not G_min > 0:
        raise ValueError("Gaussian widths must be positive")
    if max_intensity == 0:
        return np.zeros(S)

    # remove the lines that do not reach the grid, and start again
    if trunc:
        a, z = start - trunc - h, start + S * h + trunc
        if p_min < a or p_max > z:
            keep = (lines[0] >= a) & (lines[0] <= z)
            lines = (x[keep] for x in lines)
            return sum_lines(
                *lines, start, h, S, trunc, first_shared_grid, threads, info, chi
            )

    # extend the grid to hold all lines (e.g. moved out of it by the pressure shift)
    left = max(0, ceil((start - p_min) / h))
    right = max(0, ceil((p_max - start) / h) - S + 1)
    start, S_out, S = start - left * h, S, S + left + right
    if not trunc:  # lines start to go to zero out of the grid
        trunc = max(S - 1, 1) * h / (1 - SMOOTH_END)

    # one array holds all grids, one after the other. Intensities are divided by the largest
    # one, because they can be too small for numbers of 32 bits
    sizes, offsets = _layout(S, 1 + int(S).bit_length())
    out = np.zeros(offsets[-1], F)
    grids = out, offsets, sizes
    scale = 1 / max_intensity
    chi = (float(len(chi)), *map(float, chi), *NO_CHI[len(chi) + 1 :])  # see _chi
    pool = _Pool((threads or nb.get_num_threads()) if len(position) > 2000 else 1)

    # %% Step 1: make groups of lines with similar gamma_G, so that few kernels are enough.
    # In a group, the largest gamma_G is at most GROUP_RATIO times the smallest
    range_G = log2(G_max / G_min)
    n_groups = max(1, ceil(range_G / log2(GROUP_RATIO) - 1e-9))
    if n_groups > 1:
        group = (np.log2(lines[3] / G_min) * (n_groups / range_G)).astype(np.int8)
        group = np.minimum(group, n_groups - 1)

    # %% Steps 2 to 4: add each group of lines to the grids
    coarsest_grid = 0
    for i in range(n_groups):
        group_lines = lines
        if n_groups > 1:
            in_group = group == i
            if not in_group.any():
                continue
            group_lines = tuple(x[in_group] for x in lines)
            limits = _ranges(*group_lines)[4:]
        used = _add_group(
            pool,
            group_lines,
            scale,
            limits[:2],
            limits[2:],
            start,
            h,
            S,
            trunc,
            grids,
            first_shared_grid,
            info,
            chi,
        )
        coarsest_grid = max(coarsest_grid, used)
    pool.close()

    # %% Step 5: from the coarsest grid to the finest, interpolate and add to the next grid
    for grid in range(coarsest_grid, 0, -1):
        coarse = out[offsets[grid] : offsets[grid + 1]]
        fine = out[offsets[grid - 1] : offsets[grid]]
        _refine(coarse, fine)

    # %% Step 6: output. Keep the fine grid, without the extra points on each side
    first = PADDING + left
    return out[first : first + S_out].astype(np.float64) * max_intensity
