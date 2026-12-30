"""Error of every out_<case>_*.npz against the exact sum of the lines each code received, at its own points.  score.py <case>"""

import glob

from common import *
from exact import exact, whiting

c = sys.argv[1]
Z, w0, w1, h, T, P, mol, N = load(c)
cache = {}
J = f"{D}/score_{c}.json"
res = json.load(open(J)) if os.path.exists(J) else {}
for f in sorted(glob.glob(f"{D}/out_{c}_*.npz")):
    name = os.path.basename(f)[5 + len(c) : -4]
    o = np.load(f)
    stamp = os.path.getmtime(f)
    if res.get(name, {}).get("stamp") == stamp:
        continue
    x, k = o["x"], o["k"]
    L = (
        [o[q] for q in ("v", "S", "gl", "gg")]
        if "v" in o
        else [
            (load(c, int(o["n"]))[0] if "n" in o and int(o["n"]) else Z)[q]
            for q in ("v", "S", "gl", "gg")
        ]
    )
    st = max(1, len(L[0]) * len(x) // 12_000_000_000 * 2 + 1)
    s = slice(0, None, st)
    cut = 25.0 if name.endswith(("_25", "_25w")) else None
    key = (cut, len(L[0]), len(x), float(x[7]), float(L[2][0]), float(L[1][0]))
    if key not in cache:
        cache[key] = exact(*L, x[s], cut)
    ex, a = cache[key], k[s]
    q = ex > 0
    e = 100 * (a[q] / ex[q] - 1)
    pk = 100 * np.abs(a - ex).max() / ex.max()
    strong = ex > 1e-3 * ex.max()
    res[name] = dict(
        stamp=stamp,
        rms=float(np.sqrt(np.mean(e**2))),
        max=float(np.abs(e).max()),
        median=float(np.median(np.abs(e))),
        mean=float(e.mean()),
        peak=float(pk),
        rms_strong=float(np.sqrt(np.mean((100 * (a / ex - 1))[strong] ** 2))),
        stride=st,
        lines=len(L[0]),
    )
    print(c, name, {u: float("%.4g" % w) for u, w in res[name].items()}, flush=True)
    if name in ("ladder",) and len(L[0]) * len(ex) < 5e9:
        wh = whiting(*L, x[s], w1 - w0)
        np.savez(f"{D}/ref_{c}.npz", x=x[s], exact=ex, whiting=wh)
        print(
            "   Whiting formula alone vs exact",
            100 * np.sqrt(np.mean((wh / ex - 1) ** 2)),
            "ladder vs Whiting",
            100 * np.sqrt(np.mean((a / wh - 1) ** 2)),
        )
    json.dump(res, open(J, "w"), indent=1)
