"""Exact Voigt sum (Faddeeva), no truncation, unit area on an infinite range, at any sorted points x. Also a Whiting sum. Self-check when run alone."""

import numba as nb
import numpy as np
from scipy.special import wofz

R = 60.0  # |z| beyond which the 3-term rational form is used (relative error about 1e-10)


@nb.njit(fastmath=True)
def _far(v, S, gl, sg, x, lo, hi, cl, ch, k):
    for i in range(len(v)):
        a = S[i] / (sg[i] * np.sqrt(2 * np.pi)) / np.sqrt(np.pi)
        q = 1 / (sg[i] * np.sqrt(2))
        y = gl[i] * q
        for a0, b0 in ((cl[i], lo[i]), (hi[i], ch[i])):
            for j in range(a0, b0):
                X = (x[j] - v[i]) * q
                r = X * X - y * y
                m = 2 * X * y
                nr, ni = r - 1, m
                dr, di = X * (r - 1.5) - y * m, X * m + y * (r - 1.5)
                k[j] -= a * (ni * dr - nr * di) / (dr * dr + di * di)


def exact(v, S, gl, gg, x, cut=None):  # cut: sharp end of every line, in cm-1
    sg = gg / np.sqrt(2 * np.log(2))
    k = np.zeros(len(x))
    q = R * sg * np.sqrt(2)
    lo, hi = np.searchsorted(x, v - q), np.searchsorted(x, v + q)
    cl, ch = (
        (np.searchsorted(x, v - cut), np.searchsorted(x, v + cut, "right"))
        if cut
        else (0 * lo, 0 * lo + len(x))
    )
    assert not cut or cut > q.max()
    _far(v, S, gl, sg, x, lo, hi, cl, ch, k)
    n = hi - lo
    c = np.concatenate([[0], np.cumsum(n)])
    a = 0
    while a < len(v):  # near part by blocks of about 2 million points
        b = max(a + 1, int(np.searchsorted(c, c[a] + 2_000_000, "right")) - 1)
        i = np.repeat(np.arange(a, b), n[a:b])
        j = np.arange(c[b] - c[a]) - np.repeat(c[a:b] - c[a], n[a:b]) + lo[i]
        g = sg[i] * np.sqrt(2)
        if len(i):
            k += np.bincount(
                j,
                S[i] * wofz((x[j] - v[i] + 1j * gl[i]) / g).real / (g * np.sqrt(np.pi)),
                len(x),
            )
        a = b
    return k


@nb.njit(fastmath=True)
def whiting(
    v, S, gl, gg, x, T
):  # RADIS formula, unit area within T (analytic Lorentz tail)
    k = np.zeros(len(x))
    for i in range(len(v)):
        l, g = 2 * gl[i], 2 * gg[i]
        s = (l - g) / (l + g)
        w = (
            1
            - 0.18121 * (1 - s * s)
            - (0.023665 * np.exp(0.6 * s) + 0.00418 * np.exp(-1.9 * s))
            * np.sin(np.pi * s)
        ) * (l + g)
        r = l / w
        A = S[i] / (w * (1.065 + 0.447 * r + 0.058 * r * r))
        for j in range(len(x)):
            u = abs(x[j] - v[i]) / w
            u2 = u * u
            p = u2 * np.sqrt(np.sqrt(u))
            k[j] += A * (
                (1 - r) * np.exp(-2.772 * u2)
                + r / (1 + 4 * u2)
                + 0.016 * (1 - r) * r * (np.exp(-0.4 * p) - 10 / (10 + p))
            )
    return k


if __name__ == "__main__":
    r = np.random.default_rng(0)
    n = 40
    v = np.sort(r.uniform(2000, 2100, n))
    gg = np.full(n, 0.005)
    gl = 10 ** r.uniform(-4, -1, n)
    S = r.uniform(0, 1, n)
    x = np.linspace(2000, 2100, 100001)
    g = gg / np.sqrt(np.log(2))
    f = sum(
        s * wofz((x - a + 1j * b) / c).real / (c * np.sqrt(np.pi))
        for a, s, b, c in zip(v, S, gl, g)
    )
    e = abs(exact(v, S, gl, gg, x) / f - 1).max()
    print("self-check", e)
    assert e < 1e-8
    f = sum(
        s * wofz((x - a + 1j * b) / c).real / (c * np.sqrt(np.pi)) * (abs(x - a) <= 7)
        for a, s, b, c in zip(v, S, gl, g)
    )
    q = f > 0
    e = abs(exact(v, S, gl, gg, x, 7)[q] / f[q] - 1).max()
    print("self-check, cut", e)
    assert e < 1e-8
