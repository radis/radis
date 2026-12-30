"""ExoCross in its HITRAN mode. T = 296 K and a rescaled mass give the Doppler width at T without touching strengths.  exocross_run.py <case> <voigt|voigt-super> [n] [cutoff]"""

from common import *

c, prof = sys.argv[1:3]
n = int(sys.argv[3]) if len(sys.argv) > 3 else 0
L, w0, w1, h, T, P, mol, N = load(c, n)
W = int(round((w1 - w0) / h))
cut = float(sys.argv[4]) if len(sys.argv) > 4 else w1 - w0
tag = prof + ("" if len(sys.argv) < 5 else f"_{cut:g}")
R = f"{D}/ec_{c}_{tag}"
os.makedirs(R, exist_ok=True)
p = round(1.02 * L["gl"].max(), 6)
S = np.where(L["S"] > 1e-90, L["S"], 1e-90)
g = [("%.4f" % a)[1:] for a in L["gl"] / p]
assert max(map(len, g)) == 5
mass = float(L["m"][np.argmax(L["S"])]) if c in ("b1", "b2") else float(L["m"][0])
vs = ["%12.6f" % a for a in L["v"]]
ss = ["%10.4E" % a for a in S]
open(f"{R}/l.par", "w").write(
    "".join(
        f"{mol:2d}1{a}{b} 1.000E+00{e}.0000{0.:10.4f}0.000.000000{'':55s}{'':23s}{1.:7.1f}{1.:7.1f}\n"
        for a, b, e in zip(vs, ss, g)
    )
)
open(f"{R}/r.inp", "w").write(
    f"Temperature 296.0 (K)\nRange {w0} {w1} (cm-1)\n\nNpoints {W + 1}\n\nabsorption\n{prof}\n\npressure {p} (bar)\n\nmass {mass * 296 / T:.8f}\n\noffset {cut}\n\nhitran\niso {mol} 1\npf 1.0 ref 1.0\n\noutput o\ntransitions l.par\n"
)
t = []
for _ in range(1 if N > 1e6 else 2):
    a, st, mem, log = child(
        [f"{D}/../{os.environ.get("XC", "exocross")}/xcross.exe", f"{R}/r.inp"],
        R,
        f"{R}/log.txt",
    )
    t.append(a)
    assert st == 0, log[-3000:]
o = np.loadtxt(f"{R}/o.xsec")
x = w0 + h * np.arange(W + 1)
assert len(o) == W + 1 and abs(o[:, 0] - x).max() < 2e-5
print(log[-1800:])
f = lambda q: np.array([float(a) for a in q])
V = f(vs)
report(
    c,
    os.environ.get("XC", "exocross") + "_" + tag,
    x,
    o[:, 1],
    t,
    N,
    len(V),
    given=dict(v=V, S=f(ss), gl=f(g) * p, gg=3.581163e-7 * V * np.sqrt(T / mass)),
    mem=mem,
)
