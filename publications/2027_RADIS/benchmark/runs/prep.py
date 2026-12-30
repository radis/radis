"""Line lists shared by all codes. prep.py b1|b2 (after CASE=b1|b2 b1.py methods) or prep.py co|hit. Writes in_<case>.npz"""

import os
import sys

import numpy as np

D = os.path.dirname(os.path.abspath(__file__))
C = sys.argv[1]
C2 = 1.4388028496642257
LAS = D
if C in ("b1", "b2"):
    os.environ["CASE"] = C
    sys.path.insert(0, LAS)
    sys.argv = ["b1.py", "x"]
    from b1 import factory, go, lines

    Z = np.load(f"{LAS}/{C}_methods.npz")
    sf = factory("ldm")
    go(sf)
    L = lines(sf)
    assert all(np.array_equal(a, b) for a, b in zip(L, Z["lines"]))
    v, S, gl, gg = L
    El = np.asarray(sf.df1["El"], float)
    iso = (
        np.asarray(sf.df1["iso"], int)
        if "iso" in sf.df1
        else np.full(len(v), int(sf.df1.attrs["iso"]))
    )
    w0, w1, T, P, mol = (
        (500, 800, 300.0, 1.0, 2) if C == "b1" else (1300, 1800, 300.0, 1.0, 1)
    )
    h = 0.01
    m = T * (3.581163e-7 * v / gg) ** 2
if C == "co":  # ExoMol 12C16O Li2015, H2 broadening
    import urllib.request, bz2, io

    T, P, w0, w1, h, mol = 1000.0, 0.01 / 1.01325, 1900, 2300, 0.001, 5
    U = "https://www.exomol.com/db/CO/12C-16O/"
    get = lambda f: urllib.request.urlopen(
        urllib.request.Request(U + f, headers={"User-Agent": "python"}), timeout=60
    ).read()
    st = [
        l.split()[:4]
        for l in bz2.decompress(get("Li2015/12C-16O__Li2015.states.bz2"))
        .decode()
        .splitlines()
    ]
    tr = np.array(
        [
            l.split()[:3]
            for l in bz2.decompress(get("Li2015/12C-16O__Li2015.trans.bz2"))
            .decode()
            .splitlines()
        ],
        float,
    )
    pf = np.loadtxt(io.BytesIO(get("Li2015/12C-16O__Li2015.pf")))
    br = np.array(
        [
            l.split()[1:4]
            for l in get("12C-16O__H2.broad").decode().splitlines()
            if l.startswith("a0")
        ],
        float,
    )
    E = {int(a[0]): (float(a[1]), float(a[2]), float(a[3])) for a in st}
    u, l = [np.array([E[int(i)] for i in tr[:, j]]) for j in (0, 1)]
    v = u[:, 0] - l[:, 0]
    k = (v > w0) & (v < w1)
    u, l, v, A = u[k], l[k], v[k], tr[k, 2]
    o = np.argsort(v)
    u, l, v, A = u[o], l[o], v[o], A[o]
    El = l[:, 0]
    S = (
        u[:, 1]
        * A
        / (8 * np.pi * 2.99792458e10 * v**2)
        * np.exp(-C2 * El / T)
        * -np.expm1(-C2 * v / T)
        / np.interp(T, pf[:, 0], pf[:, 1])
    )
    assert (np.diff(br[:, 2]) == 1).all() and br[0, 2] == 0
    j = np.minimum(l[:, 2].astype(int), len(br) - 1)
    gl = br[j, 0] * (296 / T) ** br[j, 1] * P * 1.01325
    iso = np.ones(len(v), int)
    m = np.full(len(v), 27.99491462)
    gg = 3.581163e-7 * v * np.sqrt(T / m)
if C == "hit":  # HITEMP-2024 CO2, main isotopologue
    import h5py
    from hapi import PYTIPS

    T, P, w0, w1, h, mol = 1000.0, 0.01 / 1.01325, 2300, 2400, 0.001, 2
    f = h5py.File(
        os.path.expanduser("~")
        + "/.radisdb/hitemp/CO2_HITEMP2024/CO2_02_02273-02446_HITEMP2024.hdf5"
    )["table/columns"]
    c = {n: np.asarray(f[n]["data"]) for n in ("wav", "iso")}
    k = (c["wav"] > w0) & (c["wav"] < w1) & (c["iso"] == 1)
    v = c["wav"][k]
    c = {n: np.asarray(f[n]["data"])[k] for n in ("int", "airbrd", "Tdpair", "El")}
    El = c["El"]
    S = (
        c["int"]
        * PYTIPS(2, 1, 296.0)
        / PYTIPS(2, 1, T)
        * np.exp(-C2 * El * (1 / T - 1 / 296))
        * np.expm1(-C2 * v / T)
        / np.expm1(-C2 * v / 296)
    )
    gl = c["airbrd"] * (296 / T) ** c["Tdpair"] * P
    iso = np.ones(len(v), int)
    m = np.full(len(v), 43.98983)
    gg = 3.581163e-7 * v * np.sqrt(T / m)
    o = np.argsort(v)
    v, S, gl, gg, El = v[o], S[o], gl[o], gg[o], El[o]
o = np.argsort(v, kind="stable")
r = dict(v=v, S=S, gl=gl, gg=gg, El=El, iso=iso, m=m)
np.savez(
    f"{D}/in_{C}.npz",
    w0=w0,
    w1=w1,
    h=h,
    T=T,
    P=P,
    mol=mol,
    **{k: np.asarray(x)[o] for k, x in r.items()},
)  # P in atm
print(
    C,
    "lines",
    len(v),
    "gl",
    gl.min(),
    gl.max(),
    "gg",
    gg.min(),
    gg.max(),
    "S",
    S.min(),
    S.max(),
    "masses",
    np.unique(np.round(m, 2)),
    "iso",
    np.unique(iso),
    "PREP DONE",
)
