# -*- coding: utf-8 -*-
"""Fast sum of Voigt lines, used with ``optimization="ladder"``.

The line shape is the one of ``broadening_method="voigt_poly"``. The aim is a relative error below 1e-3 at every
wavenumber, compared to a direct sum of all lines.

How it works
------------
1. **Several grids.** A line is sharp near its center and smooth far from it. So the center is computed on a fine
   grid, and the wings on coarser and coarser grids, with steps ``wstep``, ``2 * wstep``, ``4 * wstep``... At the end,
   each grid is interpolated on the next finer one and added to it. This is done once, whatever the number of lines.
2. **Few lines:** each line is computed directly on each grid.
3. **Many lines:** all lines share about 10 curves ("shared kernels"). The shape of a line is a weighted sum of these
   curves, and the weights are the heights of the line at about 10 chosen distances from its center. The weights of
   all lines are added in a table, and each column of the table is convolved once with its curve.

The code estimates which of 2. or 3. is faster. Ranges without lines cost almost nothing.

Difference with the other methods
---------------------------------
Lines stay at their exact position, and their area is computed with a formula. Other methods of RADIS compute the area
on the grid: results differ by more than 1e-3 if a line has less than about 2 grid points per full width.

References
----------
Grids with doubling steps: Fomin 1995 (doi:10.1016/0022-4073(95)00029-K). Convolutions shared by many lines: Tan 2013
(doi:10.1016/j.jqsrt.2013.05.036) and the LDM, van den Bekerom & Pannier 2021 (doi:10.1016/j.jqsrt.2020.107476).

All functions of this file were written by AI [Claude Opus 5.6].
"""

from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
from math import ceil, floor, gamma, log2, pi, sin

import numba as nb
import numpy as np

F = np.float32
NJ = dict(fastmath=True, cache=True, error_model="numpy", nogil=True)

# Accuracy settings (see plan). With these values the relative error is below 1e-3
C = 5.0  # a grid is used from C of its steps away from the line center
E = 3.0  # windows go from 0 to 1 between the distances a and E * a
OVER = 8.0  # at least OVER grid points per half width for line centers
TOL = 4e-4  # largest relative error of the shared kernels
GROUP = 1.0  # in a group of lines, Gauss widths differ by a factor 2**GROUP at most
GH = 8  # extra points on each side of all grids, for the interpolation
GRAIN = 1e7  # operations worth starting a thread (about 1 ms)

_C1 = 2 * gamma(1 + 1 / 2.25) * 0.4 ** (-1 / 2.25)
_C2 = 2 * 10 ** (1 / 2.25) * (pi / 2.25) / sin(pi / 2.25)
_G = (pi / 2.772) ** 0.5
f0, f1, f4, f10, fm40, f256, h2, h3, h4, h5, fgs, f016, f04, r0, r1, r2, r3, r4 = (
    F(x)
    for x in (
        0,
        1,
        4,
        10,
        -40,
        1 / 256,
        1 / 2,
        1 / 6,
        1 / 24,
        1 / 120,
        -2.772,
        0.016,
        -0.4,
        126,
        -420,
        540,
        -315,
        70,
    )
)


@nb.njit(inline="always", **NJ)
def _exp(x):
    """Fast exp(x) for x < 0. Returns 0 below -40.

    Written by AI [Claude Opus 5.6]
    """
    y = max(x, fm40) * f256
    e = f1 + y * (f1 + y * (h2 + y * (h3 + y * (h4 + y * h5))))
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
def _shape(x, r, c, q):
    """Voigt line shape, with the formula of Whiting 1968. The area is not normalized here.

    x: distance to the line center / Voigt full width
    r: Lorentz full width / Voigt full width
    c, q: 0.016 * (1 - r) * r and 1 - r, computed once for each line

    Written by AI [Claude Opus 5.6]
    """
    x2 = x * x
    x225 = x2 * np.sqrt(np.sqrt(x))
    return (
        q * _exp(fgs * x2)
        + r / (f1 + f4 * x2)
        + c * (_exp(f04 * x225) - f10 / (f10 + x225))
    )


@nb.njit(inline="always", **NJ)
def _wing(x, r, c):
    """Same as _shape far from the line center, where the exponentials are zero

    Written by AI [Claude Opus 5.6]
    """
    x2 = x * x
    x225 = x2 * np.sqrt(np.sqrt(x))
    a, b = f1 + f4 * x2, f10 + x225
    return (r * b - c * f10 * a) / (a * b)


@nb.njit(inline="always", **NJ)
def _ramp(u):
    """Smooth step: 0 for u <= 0, 1 for u >= 1. Used to go from one grid to the next without a jump

    Written by AI [Claude Opus 5.6]
    """
    u = min(max(u, f0), f1)
    u2 = u * u
    return u2 * u2 * u * (r0 + u * (r1 + u * (r2 + u * (r3 + u * r4))))


@nb.njit(inline="always", **NJ)
def _widths(gl, gg, T):
    """Widths and area of a line, from its Lorentz and Gauss half widths

    Returns the Voigt full width, the ratio Lorentz / Voigt, and the area of _shape between -T and T.

    Written by AI [Claude Opus 5.6]
    """
    l, g = 2 * gl, 2 * gg
    s = (l - g) / (l + g)
    wv = (
        1
        - 0.18121 * (1 - s * s)
        - (0.023665 * np.exp(0.6 * s) + 0.00418 * np.exp(-1.9 * s)) * np.sin(pi * s)
    ) * (l + g)
    r = l / wv
    X = T / wv
    c = 0.016 * (1 - r) * r
    x125 = X * np.sqrt(np.sqrt(X))
    tail = r * (0.5 * pi - np.arctan(2 * X)) - 20 * c * (
        1 / (1.25 * x125) - 10 / (3.5 * x125 * x125 * X)
    )
    return wv, r, wv * ((1 - r) * _G + r * 0.5 * pi + c * (_C1 - _C2) - tail)


@lru_cache(maxsize=256)
def plan(h, W, T, gl, gg):
    """Choose the grids for lines with half widths in the ranges gl (Lorentz) and gg (Gauss)

    Grid number l has a step h * 2**l. Returns:

    - b: number of the grid used for line centers
    - ac: distance to the line center from which each grid is used
    - ae: same, measured from the truncation: lines are cut there, so fine grids are needed again
    - edge: whether lines are cut inside the spectral range

    Written by AI [Claude Opus 5.6]
    """
    gmin, gmax = 0.5346 * gl[0] + (0.2166 * gl[0] ** 2 + gg[0] ** 2) ** 0.5, gg[1]
    rng = (W - 1) * h
    edge = T < rng * (1 - 1e-9)
    lim = T / (2 * E) if edge else rng / (2 * E)
    b = max(0, int(floor(log2(max(gmin / (OVER * h), 1)))))
    while b and C * h * 2.0**b > lim:
        b -= 1
    ac, ae = [], []
    while True:
        l = len(ac)
        a = 0.0 if l <= b else max(C * h * 2.0**l, 5.2 * gmax)
        if l > b and a > lim:
            break
        ac.append(a)
        ae.append(C * h * 2.0**l if edge and l else 0.0)
    return b, np.array(ac), np.array(ae), edge


# %% Few lines: profiles computed line by line


@nb.njit(**NJ)
def _segment(kind, out, x0, H, wv, r, A, q0, q1, T):
    """Add a part of one line to a piece of a grid

    The points are at a distance x = abs(x0 + j * H) of the line center. The line is multiplied by a smooth window,
    which depends on ``kind`` (line center, wing, close to the truncation...).

    Written by AI [Claude Opus 5.6]
    """
    m = len(out)
    iw = F(1 / wv)
    c, q = F(0.016 * (1 - r) * r), F(1 - r)
    wing = min(abs(x0), abs(x0 + (m - 1) * H)) > 4 * wv and x0 * (x0 + (m - 1) * H) > 0
    x0, H, r, A, T = F(x0), F(H), F(r), F(A), F(T)
    i0 = F(1 / (q0 * (E - 1))) if q0 > 0 else f0
    i1 = F(1 / (q1 * (E - 1))) if q1 > 0 else f0
    q0, q1 = F(q0), F(q1)
    if kind == 0:  # wing, between two center windows
        if wing:
            for j in range(m):
                x = abs(x0 + F(j) * H)
                out[j] += (
                    A
                    * _wing(x * iw, r, c)
                    * (_ramp((x - q0) * i0) - _ramp((x - q1) * i1))
                )
        else:
            for j in range(m):
                x = abs(x0 + F(j) * H)
                out[j] += (
                    A
                    * _shape(x * iw, r, c, q)
                    * (_ramp((x - q0) * i0) - _ramp((x - q1) * i1))
                )
    elif kind == 1:  # core
        for j in range(m):
            x = abs(x0 + F(j) * H)
            out[j] += A * _shape(x * iw, r, c, q) * (f1 - _ramp((x - q1) * i1))
    elif (
        (kind == 2 or kind == 3)
        and m > 8
        and (m - 1) * H < F(0.3) * min(abs(x0), abs(x0 + F(m - 1) * H))
    ):
        # close to the truncation the line is smooth: a cubic polynomial is enough
        y0, y1, y2, y3 = (
            _shape(abs(x0) * iw, r, c, q),
            _shape(abs(x0 + F((m - 1) / 3) * H) * iw, r, c, q),
            _shape(abs(x0 + F(2 * (m - 1) / 3) * H) * iw, r, c, q),
            _shape(abs(x0 + F(m - 1) * H) * iw, r, c, q),
        )
        k0, k1 = A * y0, A * F(0.5) * (F(-11) * y0 + F(18) * y1 - F(9) * y2 + F(2) * y3)
        k2, k3 = A * F(4.5) * (F(2) * y0 - F(5) * y1 + F(4) * y2 - y3), A * F(4.5) * (
            F(3) * (y1 - y2) - y0 + y3
        )
        it = F(1 / (m - 1))
        if kind == 2:
            for j in range(m):
                s, t = T - abs(x0 + F(j) * H), F(j) * it
                out[j] += (k0 + t * (k1 + t * (k2 + t * k3))) * (
                    _ramp((s - q0) * i0) - _ramp((s - q1) * i1)
                )
        else:
            for j in range(m):
                s, t = T - abs(x0 + F(j) * H), F(j) * it
                out[j] += (k0 + t * (k1 + t * (k2 + t * k3))) * (
                    f1 - _ramp((s - q1) * i1)
                )
    elif kind == 2:
        for j in range(m):
            x = abs(x0 + F(j) * H)
            out[j] += (
                A
                * _shape(x * iw, r, c, q)
                * (_ramp((T - x - q0) * i0) - _ramp((T - x - q1) * i1))
            )
    elif kind == 3:  # truncation edge, finest grid
        for j in range(m):
            x = abs(x0 + F(j) * H)
            out[j] += A * _shape(x * iw, r, c, q) * (f1 - _ramp((T - x - q1) * i1))
    elif kind == 4:  # coarsest grid with an edge
        for j in range(m):
            x = abs(x0 + F(j) * H)
            out[j] += (
                A
                * _shape(x * iw, r, c, q)
                * _ramp((x - q0) * i0)
                * _ramp((T - x - q1) * i1)
            )
    elif kind == 5:  # coarsest grid, no edge
        for j in range(m):
            x = abs(x0 + F(j) * H)
            out[j] += A * _shape(x * iw, r, c, q) * _ramp((x - q0) * i0)
    elif kind == 6:  # core on the coarsest grid, with an edge
        for j in range(m):
            x = abs(x0 + F(j) * H)
            out[j] += A * _shape(x * iw, r, c, q) * _ramp((T - x - q1) * i1)
    else:  # one grid only
        for j in range(m):
            x = abs(x0 + F(j) * H)
            out[j] += A * _shape(x * iw, r, c, q)


@nb.njit(**NJ)
def _both_sides(kind, out, p, H, wv, r, A, lo, hi, q0, q1, T):
    """Call _segment for the points at a distance between lo and hi, left and right of the line

    Written by AI [Claude Opus 5.6]
    """
    n = len(out)
    if lo <= 0:
        sides = ((p - hi, p + hi), (1.0, 0.0))
    else:
        sides = ((p - hi, p - lo), (p + lo, p + hi))
    for a, z in sides:
        if z < a:
            continue
        j0 = max(int(ceil(a / H)) + GH, 0)
        j1 = min(int(floor(z / H)) + 1 + GH, n)
        if j1 > j0:
            _segment(kind, out[j0:j1], (j0 - GH) * H - p, H, wv, r, A, q0, q1, T)


@nb.njit(**NJ)
def _line_by_line(
    v, S, gl, gg, scale, w0, h, T, b, ac, ae, edge, out, off, rng, l0, l1
):
    """Few lines: add each line directly to grids l0 to l1 - 1

    Written by AI [Claude Opus 5.6]
    """
    L = len(ac) - 1
    for i in range(len(v)):
        wv, r, norm = _widths(gl[i], gg[i], T)
        A, p = S[i] * scale / norm, v[i] - w0
        for l in range(l0, l1):
            o, H = out[off[l] : off[l + 1]], h * 2.0**l
            if l == L:
                kind = (
                    (4 if ac[l] > 0 else 6)
                    if edge and ae[l] > 0
                    else (5 if ac[l] > 0 else 7)
                )
                _both_sides(
                    kind,
                    o,
                    p,
                    H,
                    wv,
                    r,
                    A,
                    ac[l],
                    T - ae[l] if edge else rng,
                    ac[l],
                    ae[l],
                    T,
                )
                continue
            if l >= b:
                _both_sides(
                    0 if l > b else 1,
                    o,
                    p,
                    H,
                    wv,
                    r,
                    A,
                    ac[l],
                    E * ac[l + 1],
                    ac[l],
                    ac[l + 1],
                    T,
                )
            if edge:
                _both_sides(
                    2 if l else 3,
                    o,
                    p,
                    H,
                    wv,
                    r,
                    A,
                    T - E * ae[l + 1],
                    T - ae[l],
                    ae[l],
                    ae[l + 1],
                    T,
                )


# %% Many lines: kernels shared by all lines


def _samples(h, T, rng, b, l0, l1, ac, ae, edge):
    """List the points where shared kernels are not zero, on grids l0 to l1 - 1

    Returns a list of (grid, first point, number of points). The line center comes first, if it is included.

    Written by AI [Claude Opus 5.6]
    """
    core, wings, L = [], [], len(ac) - 1
    n = int(floor(T / h + 1e-6)) if edge else 0
    for l in range(l0, l1):
        s = h * 2.0**l
        hi = (
            (int(floor((T - ae[l]) / s)) + 1 if ae[l] > 0 else n >> l)
            if edge
            else int(ceil(rng / s))
        )
        if l == L:
            ivs = [(int(ac[l] / s), hi)]
        else:
            ivs = [(int(ac[l] / s), int(ceil(E * ac[l + 1] / s)) + 1)] if l >= b else []
            if edge:
                ivs.append((int(floor((T - E * ae[l + 1]) / s)) - 1, hi))
        for lo, hi in ivs:
            if lo == 0:
                core.append((l, -hi, 2 * hi + 1))
            else:
                wings += [(l, -hi, hi - lo + 1), (l, lo, hi - lo + 1)]
    return len(core), np.array(core + wings, dtype=np.int64)


def _windows(ac, ae):
    """Store the windows of all grids in one array

    window(l) = up(l) - up(l + 1), where
    up(l) = ramp((x - w[l, 0]) * w[l, 1]) * ramp((T - x - w[l, 2]) * w[l, 3])

    Written by AI [Claude Opus 5.6]
    """
    w = np.empty((len(ac) + 1, 4), F)
    for l in range(len(ac)):
        w[l, :2] = (
            (ac[l], 1 / (ac[l] * (E - 1))) if ac[l] > 0 else (-1e30, 1)
        )  # always 1
        w[l, 2:] = (ae[l], 1 / (ae[l] * (E - 1))) if ae[l] > 0 else (-1e30, 1)
    w[-1] = (1e30, 1, 1e30, 1)  # always 0
    return w


@nb.njit(inline="always", **NJ)
def _window(x, T, a0, i0, b0, j0, a1, i1, b1, j1):
    """Value of the window of one grid at a distance x of the line center

    Written by AI [Claude Opus 5.6]
    """
    return _ramp((x - a0) * i0) * _ramp((T - x - b0) * j0) - _ramp(
        (x - a1) * i1
    ) * _ramp((T - x - b1) * j1)


@nb.njit(inline="always", **NJ)
def _coefficients(a, d, gl, gg, xr, sr, wr, T, amp):
    """Weights of one line on the shared kernels: heights of the line at the chosen distances xr

    d: distance between the line and its grid point. sr: scale of each kernel. wr: windows at xr.

    Written by AI [Claude Opus 5.6]
    """
    wv, r, norm = _widths(gl, gg, T)
    amp, iw, c, q, r, d, T = (
        F(amp / norm),
        F(1 / wv),
        F(0.016 * (1 - r) * r),
        F(1 - r),
        F(r),
        F(d),
        F(min(T, 1e20)),
    )
    a0, i0, b0, j0, a1, i1, b1, j1 = wr
    for k in range(len(a)):
        x = abs(xr[k] - d)
        a[k] = (
            sr[k]
            * amp
            * _shape(x * iw, r, c, q)
            * _window(x, T, a0[k], i0[k], b0[k], j0[k], a1[k], i1[k], b1[k], j1[k])
        )


@nb.njit(**NJ)
def _lowrank(M, tol, rmax):
    """Choose the few rows of M that are enough to rebuild all the others

    M has one row for each distance and one column for each line shape. Rows are added one by one, always the one
    that is the worst described by the rows already chosen, until the error is below tol.
    Returns the chosen rows, the shared kernels, and the error. M is modified.

    Written by AI [Claude Opus 5.6]
    """
    m, n = M.shape
    P, A = np.empty((rmax, m), F), np.zeros((rmax, rmax))
    piv, q = np.empty(rmax, np.int64), np.empty(n, F)
    norm2 = np.empty(m, F)
    err = f0
    for i in range(m):
        s, e = f0, f0
        for t in range(n):
            s += M[i, t] * M[i, t]
            e = max(e, abs(M[i, t]))
        norm2[i] = s
        err = max(err, e)
    k = 0
    while k < rmax and err >= tol:
        j = int(np.argmax(norm2))
        if norm2[j] <= 0:
            break
        piv[k] = j
        iq = F(1 / np.sqrt(norm2[j]))
        for t in range(n):
            q[t] = M[j, t] * iq
        err = f0
        for i in range(m):
            row, s, z, e = M[i], f0, f0, f0
            for t in range(n):
                s += row[t] * q[t]
            P[k, i] = s
            for t in range(n):
                y = row[t] - s * q[t]
                row[t] = y
                z += y * y
                e = max(e, abs(y))
            norm2[i] = z
            err = max(err, e)
        norm2[j] = f0
        k += 1
    # get the kernels from the chosen rows: solve a triangular system
    for i in range(k):
        for j in range(i, k):
            A[i, j] = P[i, piv[j]]
    phi = P[:k].copy()
    for i in range(k - 1, -1, -1):
        for j in range(i + 1, k):
            f = F(A[i, j])
            for t in range(m):
                phi[i, t] -= f * phi[j, t]
        f = F(1 / A[i, i])
        for t in range(m):
            phi[i, t] *= f
    return piv[:k].copy(), phi, err


@nb.njit(**NJ)
def _profiles(X, lev, D, A, B, w, T):
    """Compute examples of line shapes, used to choose the shared kernels

    One row for each distance X, one column for each example. Rows are scaled to compare errors with the height of
    the line at the same distance.

    Written by AI [Claude Opus 5.6]
    """
    m, n = len(X), len(D)
    M, wt, par = np.empty((m, n), F), np.empty(m), np.empty((n, 3))
    for t in range(n):
        par[t] = _widths(A[t], B[t], T)
    sc = par[:, 2].min()
    iw, r, am, d = (
        (1 / par[:, 0]).astype(F),
        par[:, 1].astype(F),
        (sc / par[:, 2]).astype(F),
        D.astype(F),
    )
    c, q, Tw = F(0.016) * (f1 - r) * r, f1 - r, F(min(T, 1e20))
    for k in range(m):
        x0, row = F(X[k]), M[k]
        lo, hi = F(1e30), f0
        for t in range(n):
            y = am[t] * _shape(abs(x0 - d[t]) * iw[t], r[t], c[t], q[t])
            row[t] = y
            lo, hi = min(lo, y), max(hi, y)
        wt[k] = 1 / np.sqrt(np.float64(lo) * np.float64(hi))
        s = F(wt[k])
        a0, i0, b0, j0 = w[lev[k]]
        a1, i1, b1, j1 = w[lev[k] + 1]
        for t in range(n):
            row[t] *= s * _window(abs(x0 - d[t]), Tw, a0, i0, b0, j0, a1, i1, b1, j1)
    return M, wt, sc


def _cheb(a, b, n):
    """n values between a and b, closer to each other near a and b (Chebyshev nodes)

    Written by AI [Claude Opus 5.6]
    """
    if b - a < 1e-6:
        return np.array([0.5 * (a + b)])
    return 0.5 * (a + b) + 0.5 * (b - a) * np.cos(np.pi * (np.arange(n) + 0.5) / n)


def _pad4(a):
    """Add rows of zeros to get a multiple of 4 rows: loops are faster

    Written by AI [Claude Opus 5.6]
    """
    b = np.zeros(((len(a) + 3) // 4 * 4, *a.shape[1:]), a.dtype)
    b[: len(a)] = a
    return b


@lru_cache(maxsize=32)
def shared_kernels(h, W, T, l0, l1, gl, gg, tol=TOL, rmax=48):
    """Compute the shared kernels of grids l0 to l1 - 1

    They depend on the ranges of widths gl (Lorentz) and gg (Gauss), not on the lines. They are kept in memory for the
    next calls, for instance in a fit.

    Written by AI [Claude Opus 5.6]
    """
    rng = (W - 1) * h
    b, ac, ae, edge = plan(h, W, T, gl, gg)
    core, seg = _samples(h, T, rng, b, l0, l1, ac, ae, edge)
    off = np.concatenate([[0], np.cumsum(seg[:, 2])])
    X = np.concatenate([(m0 + np.arange(n)) * h * 2.0**l for l, m0, n in seg])
    lev, w = np.repeat(seg[:, 0], seg[:, 2]), _windows(ac, ae)
    D, A, B = np.meshgrid(
        _cheb(-0.5, 0.5, 6 if core else 4) * h * 2.0**l0,
        np.exp(_cheb(*np.log(gl), 4 + int(log2(gl[1] / gl[0])))),
        np.exp(_cheb(*np.log(gg), 4 + int(4 * log2(gg[1] / gg[0])))),
        indexing="ij",
    )
    M, wt, sc = _profiles(X, lev, D.ravel(), A.ravel(), B.ravel(), w, T)
    nc = off[1] if core else 0
    Mw = M[nc:].copy() if core else M
    pw, chi, err = _lowrank(Mw, tol, rmax)
    chi = _pad4((chi / (wt[nc:] * sc)).astype(F))
    if core:
        piv, ph, err_core = _lowrank(M, tol, rmax)
        err = max(err, err_core)
        phi = _pad4(_pad4((ph[:, :nc] / (wt[:nc] * sc)).astype(F).T).T).copy()
        Cw = np.zeros(
            (len(phi), len(chi)), F
        )  # densities of the wings = densities @ Cw
        Cw[: len(piv), : len(pw)] = ph[:, nc + pw]
    else:
        piv, phi, Cw = pw, None, None
    xr, sr, wr = (
        _pad4(X[piv].astype(F)),
        _pad4((wt[piv] * sc).astype(F)),
        _pad4(np.hstack([w[lev[piv]], w[lev[piv] + 1]])).T.copy(),
    )
    chis = [
        _pad4(chi[:, off[i] - nc : off[i + 1] - nc].T).T.copy()
        for i in range(core, len(seg))
    ]
    return dict(
        xr=xr,
        sr=sr,
        wr=wr,
        core=seg[0] if core else None,
        seg=seg[core:],
        phi=phi,
        chi=chis,
        Cw=Cw,
        err=err,
        rank=(len(piv), len(pw)),
    )


@nb.njit(**NJ)
def _cells(v, w0, iH, n):
    """List the grid points that have at least one line, and find the grid point of each line

    Written by AI [Claude Opus 5.6]
    """
    N = len(v)
    k, last, ordered = np.empty(N, np.int32), -1, True
    for i in range(N):
        q = int(floor((v[i] - w0) * iH + 0.5))
        ordered &= q >= last
        k[i] = last = q
    ids, c = np.empty(min(N, n), np.int64), 0
    if ordered:
        last = -1
        for i in range(N):
            if k[i] != last:
                last = k[i]
                ids[c] = last
                c += 1
            k[i] = c - 1
        return k, ids[:c]
    f = np.zeros(n, np.int32)
    for i in range(N):
        f[k[i]] = 1
    for j in range(n):
        if f[j]:
            ids[c] = j
            f[j] = c
            c += 1
    for i in range(N):
        k[i] = f[k[i]]
    return k, ids[:c]


@nb.njit(**NJ)
def _deposit(v, S, gl, gg, scale, w0, H, k, ids, rho, xr, sr, wr, T):
    """Add the weights of each line to the row of its grid point, in the table rho

    Written by AI [Claude Opus 5.6]
    """
    a = np.empty(len(xr), F)
    for i in range(len(v)):
        _coefficients(
            a, v[i] - w0 - ids[k[i]] * H, gl[i], gg[i], xr, sr, wr, T, S[i] * scale
        )
        o = rho[k[i]]
        for q in range(len(a)):
            o[q] += a[q]


@nb.njit(inline="always", **NJ)
def _node(i, s):
    """Width number i of the table made by _table. There are 2**s widths between w and 2 * w

    Written by AI [Claude Opus 5.6]
    """
    m = 1 << s
    e = i // m
    return 2.0 ** (e - 1023) * (1 + (i - e * m) / m)


@nb.njit(**NJ)
def _table(nd, nl, ng, sl, sg, l0, g0, H, xr, sr, wr, T):
    """Compute the weights in advance, for a set of positions and widths

    With many lines, reading this table is faster than computing the weights of each line.

    Written by AI [Claude Opus 5.6]
    """
    t = np.empty((ng, nl, nd, len(xr)), F)
    for ig in range(ng):
        for il in range(nl):
            for i in range(nd):
                _coefficients(
                    t[ig, il, i],
                    (i / (nd - 1) - 0.5) * H,
                    _node(l0 + il, sl),
                    _node(g0 + ig, sg),
                    xr,
                    sr,
                    wr,
                    T,
                    1.0,
                )
    return t


@nb.njit(**NJ)
def _deposit_table(v, S, gl, gg, scale, w0, iH, k, ids, table, sl, sg, l0, g0, rho):
    """Same as _deposit, with weights interpolated in the table made by _table

    If k is empty, rho has one row for each point of the grid.

    Written by AI [Claude Opus 5.6]
    """
    ng, nl, nd, R = table.shape
    t = table.reshape(-1)
    bl, bg = gl.view(np.int64), gg.view(np.int64)
    fl, ml, fg, mg = (
        F(1 / (1 << (52 - sl))),
        (1 << (52 - sl)) - 1,
        F(1 / (1 << (52 - sg))),
        (1 << (52 - sg)) - 1,
    )
    A = nd * R
    BB = nl * A
    fd, all_cells, buf = F(nd - 1), len(k) == 0, np.empty(R, F)
    for i in range(len(v)):
        p = (v[i] - w0) * iH
        if all_cells:
            c = int(p + 0.5)
            y = F(p - c + 0.5) * fd
        else:
            c = k[i]
            y = F(p - ids[c] + 0.5) * fd
        iy = min(max(int(y), 0), nd - 2)
        y -= F(iy)
        zl, zg = F(bl[i] & ml) * fl, F(bg[i] & mg) * fg
        j0 = ((bg[i] >> (52 - sg)) - g0) * BB + ((bl[i] >> (52 - sl)) - l0) * A + iy * R
        s = F(S[i] * scale)
        w1 = s * zg
        w0_ = s - w1
        w01, w11 = w0_ * zl, w1 * zl
        w00, w10 = w0_ - w01, w1 - w11
        b1, d1, f_, h1 = w00 * y, w01 * y, w10 * y, w11 * y
        a1, c1, e1, g1 = w00 - b1, w01 - d1, w10 - f_, w11 - h1
        t0, t1 = t[j0 : j0 + 2 * R], t[j0 + A : j0 + A + 2 * R]
        t2, t3 = t[j0 + BB : j0 + BB + 2 * R], t[j0 + BB + A : j0 + BB + A + 2 * R]
        for q in range(R):
            buf[q] = ((a1 * t0[q] + b1 * t0[q + R]) + (c1 * t1[q] + d1 * t1[q + R])) + (
                (e1 * t2[q] + f_ * t2[q + R]) + (g1 * t3[q] + h1 * t3[q + R])
            )
        o = rho[c]
        for q in range(R):
            o[q] += buf[q]


@nb.njit(**NJ)
def _scatter(rho, ids, out, phi, m0):
    """Convolve the weights with the shared kernels, when few grid points have lines

    Written by AI [Claude Opus 5.6]
    """
    R, M = phi.shape
    n = len(out)
    for c in range(len(ids)):
        j0 = ids[c] + m0
        lo, hi = max(0, -j0), min(M, n - j0)
        if hi <= lo:
            continue
        o = out[j0 + lo : j0 + hi]
        for q in range(0, R, 4):
            p0, p1, p2, p3 = (
                phi[q, lo:hi],
                phi[q + 1, lo:hi],
                phi[q + 2, lo:hi],
                phi[q + 3, lo:hi],
            )
            a0, a1, a2, a3 = rho[c, q], rho[c, q + 1], rho[c, q + 2], rho[c, q + 3]
            for i in range(hi - lo):
                o[i] += a0 * p0[i] + a1 * p1[i] + a2 * p2[i] + a3 * p3[i]


@nb.njit(**NJ)
def _convolve(rho, out, phi, m0):
    """Convolve the weights with the shared kernels, when most grid points have lines

    Written by AI [Claude Opus 5.6]
    """
    R, M = phi.shape
    N, n, B = rho.shape[1], len(out), 512
    for a in range(0, n, B):  # blocks of the output stay in cache
        for m in range(0, M, 4):
            lo, hi = max(a, m0 + m + 3), min(a + B, n, N + m0 + m)
            if hi <= lo:
                continue
            o, s, k = out[lo:hi], lo - m0 - m - 3, hi - lo
            for r in range(0, R, 2):
                x, y = rho[r, s : s + k + 3], rho[r + 1, s : s + k + 3]
                p0, p1, p2, p3 = phi[r, m], phi[r, m + 1], phi[r, m + 2], phi[r, m + 3]
                q0, q1, q2, q3 = (
                    phi[r + 1, m],
                    phi[r + 1, m + 1],
                    phi[r + 1, m + 2],
                    phi[r + 1, m + 3],
                )
                for i in range(k):
                    o[i] += (
                        p0 * x[i + 3]
                        + p1 * x[i + 2]
                        + p2 * x[i + 1]
                        + p3 * x[i]
                        + q0 * y[i + 3]
                        + q1 * y[i + 2]
                        + q2 * y[i + 1]
                        + q3 * y[i]
                    )


@nb.njit(**NJ)
def _rows(rho, ids, i0, n):
    """Copy the weights to a full table without gaps, as needed by _convolve

    Written by AI [Claude Opus 5.6]
    """
    R = rho.shape[1]
    t = np.zeros((R, n + 6), F)
    for c in range(len(ids)):
        j = ids[c] - i0 + 3
        for r in range(R):
            t[r, j] = rho[c, r]
    return t


SAFE = dict(NJ, fastmath={"reassoc", "nsz"})  # "fastmath=True" would ignore NaNs


@nb.njit(**SAFE)
def _total(v, S, gl, gg):
    """Sum of all numbers. It is NaN or infinite if one of them is

    Written by AI [Claude Opus 5.6]
    """
    z = 0.0
    for i in range(len(S)):
        z += v[i] + S[i] + gl[i] + gg[i]
    return z


@nb.njit(**NJ)
def _minmax(v, S, gl, gg):
    """Smallest and largest values of the positions, intensities and widths

    Written by AI [Claude Opus 5.6]
    """
    s, a, b, c, d, v0, v1 = 0.0, np.inf, 0.0, np.inf, 0.0, np.inf, -np.inf
    for i in range(len(S)):
        v0, v1 = min(v0, v[i]), max(v1, v[i])
        s = max(s, abs(S[i]))
        a, b, c, d = min(a, gl[i]), max(b, gl[i]), min(c, gg[i]), max(d, gg[i])
    return np.array([-v0, v1, s, -a, b, -c, d])


@nb.njit(**SAFE)
def _ranges(v, S, gl, gg):
    """Check that all numbers are finite. Returns the ranges of positions and widths, and the largest intensity

    Written by AI [Claude Opus 5.6]
    """
    z, m = 0.0, np.full(7, -np.inf)
    for i in range(0, len(S), 1024):
        a = v[i : i + 1024], S[i : i + 1024], gl[i : i + 1024], gg[i : i + 1024]
        z += _total(*a)
        m = np.maximum(m, _minmax(*a))
    return np.isfinite(z), -m[0], m[1], m[2], -m[3], m[4], -m[5], m[6]


_W = np.array([1225.0, -245.0, 49.0, -5.0], F) / F(
    2048
)  # interpolation at mid-point, 8 points


@nb.njit(**NJ)
def _coarsen(rho, ids, n2):
    """Move the weights to the next grid, which has a step twice as large

    Written by AI [Claude Opus 5.6]
    """
    w = _W
    R, hp = rho.shape[1], 4
    cap = min(n2, len(ids) * 2 * hp)
    r2, i2, c, last = np.zeros((cap, R), F), np.empty(cap, np.int64), 0, -1
    for s in range(len(ids)):
        k = ids[s] + GH
        q = k >> 1
        a, z = max(q - hp + 1, 0), min(q + hp, n2 - 1)
        for j in range(max(a, last + 1), z + 1):
            i2[c] = j
            c += 1
            last = j
        base = c - 1 - last  # cells a to last are contiguous
        src = rho[s]
        if (k & 1) == 0:
            o = r2[base + q]
            for r in range(R):
                o[r] += src[r]
        else:
            for m in range(hp):
                for j in (q - m, q + 1 + m):
                    if 0 <= j < n2:
                        o = r2[base + j]
                        for r in range(R):
                            o[r] += w[m] * src[r]
    return r2[:c], i2[:c]


@nb.njit(**NJ)
def _refine(c, f):
    """Interpolate the grid c on the next finer grid f, and add it to f. Uses 8 points

    Written by AI [Claude Opus 5.6]
    """
    w0, w1, w2, w3 = _W[0], _W[1], _W[2], _W[3]
    o = GH // 2  # fine point 2 i <-> coarse point i + o
    n = min(len(f) // 2, len(c) - o - 4)
    a0, a1, a2, a3, a4, a5, a6, a7 = (
        c[o - 3 : o - 3 + n],
        c[o - 2 : o - 2 + n],
        c[o - 1 : o - 1 + n],
        c[o : o + n],
        c[o + 1 : o + 1 + n],
        c[o + 2 : o + 2 + n],
        c[o + 3 : o + 3 + n],
        c[o + 4 : o + 4 + n],
    )
    for i in range(n):
        f[2 * i] += a3[i]
        f[2 * i + 1] += (
            w0 * (a3[i] + a4[i])
            + w1 * (a2[i] + a5[i])
            + w2 * (a1[i] + a6[i])
            + w3 * (a0[i] + a7[i])
        )


def _bits(x, s):
    """Number of the width x in the table made by _table

    Written by AI [Claude Opus 5.6]
    """
    return int(np.array([x], dtype=np.float64).view(np.int64)[0]) >> (52 - s)


def _layout(W, nl):
    """Number of points of each grid, and where each grid starts in the output array

    Written by AI [Claude Opus 5.6]
    """
    n = [((W - 1 + 2**l - 1) >> l) + 1 + 2 * GH for l in range(nl)]
    return n, np.concatenate([[0], np.cumsum(n)])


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
        self.jobs.append(self.pool.submit(f, *args)) if self.pool else f(*args)

    def now(self, f, *args):
        """Run f now, without a thread

        Written by AI [Claude Opus 5.6]
        """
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


def _spread(pool, rho, ids, jobs):
    """Convolve the weights with the shared kernels, with the faster method

    jobs: list of (output grid, kernels, first point)

    Written by AI [Claude Opus 5.6]
    """
    i0, span = ids[0], ids[-1] - ids[0] + 1
    dense = len(ids) > 0.6 * span and len(ids) > 50
    if dense:
        rt = _rows(rho, ids, i0, span)
    for out, phi, m0 in jobs:
        m0 += GH
        nt = min(pool.n, max(1, int(len(ids) * phi.size / GRAIN)))
        run = pool.do if nt > 1 else pool.now
        cut = np.linspace(0, len(out), nt + 1).astype(int)
        for a, z in zip(cut[:-1], cut[1:]):
            if dense:
                run(_convolve, rt, out[a:z], phi, m0 + i0 - 3 - a)
                continue
            c0 = np.searchsorted(ids, a - m0 - phi.shape[1])
            c1 = np.searchsorted(ids, z - m0 + 1)
            run(_scatter, rho[c0:c1], ids[c0:c1], out[a:z], phi, m0 - a)
    pool.wait()


def _table_size(H, gl, gg, core):
    """Number of positions and widths needed in the table made by _table

    Written by AI [Claude Opus 5.6]
    """
    if core:
        x = (
            log2(max(3 * gg[0] / gl[0], 1)) ** 0.5
        )  # the Gaussian matters up to x half widths
        d, g = (
            max(
                1.4 / (0.5346 * gl[0] + (0.2166 * gl[0] ** 2 + gg[0] ** 2) ** 0.5),
                1.386 * x / gg[0],
            )
            * H,
            1.386 * x * x,
        )
    else:
        d, g = 2.5 / C, 0.0
    g = max(g, 1.5 * min(1, gg[1] / gl[0]))
    return 2 + int(d / 0.05), 5, max(1, ceil(log2(g / 0.07)))


def _shared(pool, v, S, gl, gg, scale, rl, rg, w0, h, T, l0, l1, B, out, n, off):
    """Many lines: add all lines to grids l0 to l1 - 1 with shared kernels

    Written by AI [Claude Opus 5.6]
    """
    H = h * 2.0**l0
    ws, par, N, R = w0 - GH * H, (B["xr"], B["sr"], B["wr"], T), len(v), len(B["xr"])
    every = N > n[l0] / 4
    k, ids = (
        (np.empty(0, np.int32), np.arange(n[l0]))
        if every
        else _cells(v, ws, 1 / H, n[l0])
    )
    nd, sl, sg = _table_size(H, rl, rg, B["core"] is not None)
    i0, g0 = _bits(rl[0], sl), _bits(rg[0], sg)
    nl, ng = _bits(rl[1], sl) - i0 + 2, _bits(rg[1], sg) - g0 + 2
    nt = min(pool.n, max(1, N // 20000))
    if N > 2 * nd * nl * ng:
        t = _table(nd, nl, ng, sl, sg, i0, g0, H, *par)
        f, args = _deposit_table, (ws, 1 / H, k, ids, t, sl, sg, i0, g0)
    else:
        if every:
            k, ids = _cells(v, ws, 1 / H, n[l0])
        f, args = _deposit, (ws, H, k, ids)
    rhos = [np.zeros((len(ids), R), F) for _ in range(nt)]
    cut = np.linspace(0, N, nt + 1).astype(int)
    for r, a, z in zip(rhos, cut[:-1], cut[1:]):
        s = slice(a, z)
        kk = k[s] if len(k) else k
        if f is _deposit:
            pool.do(f, v[s], S[s], gl[s], gg[s], scale, ws, H, kk, ids, r, *par)
        else:
            pool.do(f, v[s], S[s], gl[s], gg[s], scale, ws, 1 / H, kk, *args[3:], r)
    pool.wait()
    rho = rhos[0]
    for r in rhos[1:]:
        rho += r
    if B["core"] is not None:
        l, m0, _ = B["core"]
        _spread(pool, rho, ids, [(out[off[l] : off[l + 1]], B["phi"], m0 - GH)])
        rho = rho @ B["Cw"]
    for l in range(l0, l1):
        if l > l0:
            rho, ids = _coarsen(rho, ids, n[l])
        _spread(
            pool,
            rho,
            ids,
            [
                (out[off[l] : off[l + 1]], x, m0 - GH)
                for (ls, m0, _), x in zip(B["seg"], B["chi"])
                if ls == l
            ],
        )


@lru_cache(maxsize=256)
def _first_shared_level(N, W, b, L, edge, h, gl, gg, threads=1):
    """Choose the first grid where shared kernels are faster than line by line

    Times are estimates in ns. The constants were fitted on an ARM Neoverse V1 processor, with 1 and 16 threads and 12
    to 5 million lines. On another processor the choice may not be the fastest, but the result is as accurate.

    Written by AI [Claude Opus 5.6]
    """
    core = 2 * E * max(2 * C, 5.2 * gg[1] / (h * 2.0**b))  # points of the core
    pts = (4 if edge else 2) * (2 * E - 1) * C  # points of the wings, for each level
    octaves = log2(gl[1] / gl[0]), log2(gg[1] / gg[0])
    par = min(threads, max(1, N // 20000))
    best = None
    for l0 in range(b, L + 2):
        t = 0.0
        if l0 > b:  # line by line, one thread per level
            t = N * (23 + core * 12.6 + (l0 - b) * pts * 3.5)
            t /= max(1, 0.95 * min(threads, l0))
        if l0 <= L:
            t += 2.5e6 if l0 == b else 0.75e6  # kernels
            nd, sl, sg = _table_size(h * 2.0**l0, gl, gg, l0 == b)
            nodes = nd * (octaves[0] * 2**sl + 2) * (octaves[1] * 2**sg + 2)
            if N > 2 * nodes:
                t += nodes * 490 + N * 21.5 / par
            else:
                t += N * 225 / par
            for l in range(l0, L + 1):
                first = l == l0 == b
                cells = W / 2.0**l
                full = 1 - np.exp(-(N if l == l0 else 14 * N) / cells)
                cells *= full
                work = cells * pts * (core / pts * 3 + 0.75 if first else 2)
                t += 5e4 + cells * (267 if first else 20)  # move densities
                t += (
                    work
                    * (0.167 if full > 0.6 else 0.713)
                    / min(threads, 4, max(1, work / GRAIN))
                )
        if best is None or t < best[0]:
            best = (t, l0)
    return best[1]


def _round_out(r, n):
    """Make a range a bit wider, so that kernels are reused if the widths change a little

    Written by AI [Claude Opus 5.6]
    """
    return 2.0 ** (floor(n * log2(r[0]) + 1e-9) / n), 2.0 ** (
        ceil(n * log2(r[1]) - 1e-9) / n
    )


def _add_lines(pool, v, S, gl, gg, scale, rl, rg, w0, h, W, T, out, off, n, l0, info):
    """Add a group of lines to all grids. Returns the number of the coarsest grid used

    Written by AI [Claude Opus 5.6]
    """
    N = len(v)
    if rl[0] < 1e-7 * rg[1]:  # e.g. missing coefficients
        gl = np.maximum(gl, 1e-7 * rg[1])
        rl = gl.min(), gl.max()
    ql, qg = tuple(rl), tuple(rg)
    if (
        N < 1e6
    ):  # else computing kernels is negligible, and a tighter range needs fewer of them
        ql, qg = _round_out(rl, 4), _round_out(rg, 16)
    b, ac, ae, edge = plan(h, W, T, ql, qg)
    L = len(ac) - 1
    if l0 is None:
        l0 = _first_shared_level(N, W, b, L, edge, h, ql, qg, pool.n)
    l0 = min(max(l0, b), L + 1)
    fine = (
        (0, b) if l0 == b and edge else (0, 0)
    )  # truncation edges on grids finer than the one of line cores
    if N * b * 200 < 2e6 + 100 * W:
        fine_by_line, fine = fine, (0, 0)
    else:
        fine_by_line = 0, 0
    kernels = [
        (i, j, shared_kernels(h, W, T, i, j, ql, qg))
        for i, j in (fine, (l0, L + 1))
        if j > i
    ]
    if any(
        B["err"] >= TOL for _, _, B in kernels
    ):  # widths too different: not reached for groups of lines
        l0, kernels, fine_by_line = L + 1, [], (0, 0)
    if l0 > b:
        for l in range(l0) if pool.n > 1 else [None]:
            a, z = (0, l0) if l is None else (l, l + 1)
            pool.do(
                _line_by_line,
                v,
                S,
                gl,
                gg,
                scale,
                w0,
                h,
                T,
                b,
                ac,
                ae,
                edge,
                out,
                off,
                (W - 1) * h,
                a,
                z,
            )
        pool.wait()
    elif fine_by_line[1]:
        _line_by_line(
            v,
            S,
            gl,
            gg,
            scale,
            w0,
            h,
            T,
            b,
            ac,
            ae,
            edge,
            out,
            off,
            (W - 1) * h,
            *fine_by_line,
        )
    for i, j, B in kernels:
        _shared(pool, v, S, gl, gg, scale, rl, rg, w0, h, T, i, j, B, out, n, off)
    if info is not None:
        info.append(
            dict(
                lines=N,
                core_level=b,
                first_shared_level=l0,
                top_level=L,
                kernels=kernels[-1][2]["rank"] if kernels else None,
            )
        )
    return L


def sum_lines(v, S, gl, gg, w0, h, W, T=None, l0=None, threads=None, info=None):
    """Sum of Voigt lines on the grid ``w0 + h * arange(W)``. This is the main function of this file.

    Written by AI [Claude Opus 5.6]

    Parameters
    ----------
    v, S, gl, gg: arrays (float64)
        positions, intensities, Lorentz half widths and Gauss half widths of the lines (half widths at half maximum)
    w0, h, W: float, float, int
        first point, step and number of points of the grid
    T: float
        truncation: lines are cut at this distance of their center. ``None``: lines are not cut.

    Other Parameters
    ----------------
    l0: int
        first grid where shared kernels are used. Finer grids are computed line by line. Default: the fastest choice.
    threads: int
        default: number of threads of Numba
    info: list
        the choices made for each group of lines are added to this list

    Returns
    -------
    array (float64, size W)
    """
    v, S, gl, gg = (np.ascontiguousarray(x, dtype=np.float64) for x in (v, S, gl, gg))
    if len(v) == 0:
        return np.zeros(W)
    finite, v0, v1, smax, *r = _ranges(v, S, gl, gg)
    if not finite:
        raise ValueError(
            "Line positions, intensities and widths must be finite numbers"
        )
    if not r[2] > 0:
        raise ValueError("Gaussian widths must be positive")
    if smax == 0:
        return np.zeros(W)
    if T and (
        v0 < w0 - T - h or v1 > w0 + W * h + T
    ):  # some lines do not reach the grid
        m = (v >= w0 - T - h) & (v <= w0 + W * h + T)
        return sum_lines(v[m], S[m], gl[m], gg[m], w0, h, W, T, l0, threads, info)
    # the grid is extended to hold all lines (e.g. moved out of it by the pressure shift)
    left, right = max(0, ceil((w0 - v0) / h)), max(0, ceil((v1 - w0) / h) - W + 1)
    w0, Wo, W = w0 - left * h, W, W + left + right
    T = T or max(W - 1, 1) * h
    n, off = _layout(W, 1 + int(W).bit_length())
    out = np.zeros(off[-1], F)
    pool = _Pool((threads or nb.get_num_threads()) if len(v) > 2000 else 1)
    # groups of similar Gauss widths, so that few shared kernels are enough
    ng = max(1, ceil(log2(r[3] / r[2]) / GROUP - 1e-9))
    top, group = 0, (
        np.minimum(
            (np.log2(gg / r[2]) * (ng / log2(r[3] / r[2]))).astype(np.int8), ng - 1
        )
        if ng > 1
        else None
    )
    for i in range(ng):
        a, w = (v, S, gl, gg), r
        if ng > 1:
            m = group == i
            if not m.any():
                continue
            a = tuple(x[m] for x in a)
            w = _ranges(*a)[4:]
        top = max(
            top,
            _add_lines(
                pool, *a, 1 / smax, w[:2], w[2:], w0, h, W, T, out, off, n, l0, info
            ),
        )
    for l in range(top, 0, -1):
        _refine(out[off[l] : off[l + 1]], out[off[l - 1] : off[l]])
    pool.close()
    return out[GH + left : GH + left + Wo].astype(np.float64) * smax
