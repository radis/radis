"""Bharadwaj 2024, cases 1 (CO2) and 2 (H2O): 300 K, 1 atm, 20% in air, step 0.01: LDM and ladder against two line-by-line sums.
usage: b1.py methods|exact|whiting"""

import sys

sys.path.insert(0, "/".join(__file__.split("/")[:-2]) or "..")
import json, time, warnings

warnings.filterwarnings("ignore")
import numba as nb
import numpy as np
from scipy.special import wofz

import radis
from radis import SpectrumFactory

import os

CASE = os.environ.get("CASE", "b1")
if CASE == "b1":
    radis.__version__ = "1.0.0"  # label of the cached CO2 list
MOL, W0, W1, H, T = dict(
    b1=("CO2", 500.0, 800.0, 0.01, 300.0), b2=("H2O", 1300.0, 1800.0, 0.01, 500.0)
)[CASE]
MODES = dict(
    ldm=("auto", "simple", "voigt_poly"),
    ldm_fft=(False, "simple", "fft"),
    ladder=("auto", "ladder", "voigt_poly"),
)
cur = {}
orig = SpectrumFactory._calc_broadening


def timed(self):
    s = time.perf_counter()
    r = orig(self)
    cur["t"] = time.perf_counter() - s
    cur["r"] = r
    return r


SpectrumFactory._calc_broadening = timed


def factory(mode):
    sp, opt, meth = MODES[mode]
    radis.config["SPARSE_WAVERANGE"] = sp
    sf = SpectrumFactory(
        W0,
        W1,
        molecule=MOL,
        isotope="all",
        wstep=H,
        truncation=None if meth == "fft" else T,
        neighbour_lines=0,
        cutoff=0,
        verbose=0,
        optimization=opt,
        broadening_method=meth,
    )
    sf.warnings.update(
        {k: "ignore" for k in sf.warnings if isinstance(sf.warnings[k], str)}
    )
    sf.fetch_databank("hitran", load_columns="equilibrium")
    return sf


def go(sf):
    return sf.eq_spectrum(
        Tgas=300.0, pressure=1.01325, mole_fraction=0.2, path_length=5.0
    )


def lines(sf):
    d = sf.df1
    return [
        np.asarray(d[c], float) for c in ("shiftwav", "S", "hwhm_lorentz", "hwhm_gauss")
    ]


@nb.njit(fastmath=True)
def far(
    v, S, gl, sg, w0, h, W, m, k
):  # |z| > 700: three-term rational form of the Faddeeva function, relative error below 1e-15
    for i in range(len(v)):
        c = int(round((v[i] - w0) / h))
        a = S[i] / (sg[i] * np.sqrt(2 * np.pi))
        q = 1 / (sg[i] * np.sqrt(2))
        y = gl[i] * q
        for lo, hi in ((0, min(W, max(0, c - m))), (max(0, min(W, c + m + 1)), W)):
            for j in range(lo, hi):
                x = (w0 + j * h - v[i]) * q
                z2r = x * x - y * y
                z2i = 2 * x * y  # w = i/sqrt(pi) * (z2-1) / (z (z2-1.5))
                nr, ni = z2r - 1, z2i
                dr, di = x * (z2r - 1.5) - y * z2i, x * z2i + y * (z2r - 1.5)
                k[j] += a * -(ni * dr - nr * di) / (dr * dr + di * di) / np.sqrt(np.pi)


def exact(L, W, m=100):
    v, S, gl, gg = L
    sg = gg / np.sqrt(2 * np.log(2))
    k = np.zeros(W)
    far(v, S, gl, sg, W0, H, W, m, k)
    c = np.rint((v - W0) / H).astype(int)
    for a in range(0, len(v), 5000):
        s = slice(a, a + 5000)
        j = c[s, None] + np.arange(-m, m + 1)
        x = W0 + j * H - v[s, None]
        g = sg[s, None]
        y = (
            S[s, None]
            * wofz((x + 1j * gl[s, None]) / (g * np.sqrt(2))).real
            / (g * np.sqrt(2 * np.pi))
        )
        ok = (j >= 0) & (j < W)
        np.add.at(k, j[ok], y[ok])
    return k


if __name__ == "__main__":
    task = sys.argv[1]
    sf = factory("ldm")
    s = go(sf)
    L = lines(sf)
    w, k = [np.asarray(x) for x in cur["r"]]
    scale = float(np.median(np.asarray(s.get("abscoeff", wunit="cm-1")[1]) / k))
    W = len(w)
    print(
        "lines",
        len(L[0]),
        "W",
        W,
        w[0],
        w[-1],
        "scale",
        scale,
        "gl",
        L[2].min(),
        L[2].max(),
        "gg",
        L[3].min(),
        L[3].max(),
        flush=True,
    )
    if task == "methods":
        out = dict(w=w, scale=scale, lines=np.array(L))
        info = dict(N=len(L[0]))
        for m in MODES:
            sf = factory(m)
            t, tot = [], []
            for _ in range(6):
                a = time.perf_counter()
                go(sf)
                tot.append(time.perf_counter() - a)
                t.append(cur["t"])
            assert np.array_equal(lines(sf)[0], L[0])
            out[m] = np.asarray(cur["r"][1])
            info[m] = dict(broadening=min(t), total=min(tot))
            print(m, t, tot, flush=True)
        np.savez(CASE + "_methods.npz", **out)
        json.dump(info, open(CASE + "_times.json", "w"))
    if task == "exact":  # self-check: the fast sum against wofz everywhere, on 30 lines
        i = np.linspace(0, len(L[0]) - 1, 30).astype(int)
        l = [x[i] for x in L]
        sg = l[3] / np.sqrt(2 * np.log(2))
        f = sum(
            S
            * wofz(((W0 + H * np.arange(W) - v) + 1j * gl) / (g * np.sqrt(2))).real
            / (g * np.sqrt(2 * np.pi))
            for v, S, gl, g in zip(*l[:3], sg)
        )
        e = np.abs(exact(l, W) / f - 1).max()
        print("self-check", e)
        assert e < 1e-9
        a = time.perf_counter()
        np.save(CASE + "_exact.npy", exact(L, W))
        print("exact s", time.perf_counter() - a)
    if task == "whiting":
        from ref import direct

        a = time.perf_counter()
        k, b = direct(*L, W0, H, W, T, 1)
        np.save(CASE + "_whiting.npy", np.array([k, b]))
        print("whiting s", time.perf_counter() - a)
    print("DONE", task)
