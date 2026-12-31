"""MARFA: step 1/2048 cm-1 fixed by the code, no option.  marfa_run.py <case> [n] [cutoff].  MARFA=MARFA_timer: broadening step only, see marfa_timer.py"""

from common import *

c = sys.argv[1]
n = int(sys.argv[2]) if len(sys.argv) > 2 else 0
L, w0, w1, h, T, P, mol, N = load(c, n)
MV = os.environ.get("MARFA", "MARFA")
STEP = MV != "MARFA"
M = f"{D}/../{MV}"
R = f"{D}/ma_{c}" + "_step" * STEP
import shutil, glob

if L["El"].max() > 15000:
    L["El"] = (
        0 * L["El"]
    )  # its Boltzmann factor is in single precision: 0/0 above about 18000 cm-1. Same strengths at T, given through a zero lower state energy
cut = float(sys.argv[3]) if len(sys.argv) > 3 else w1 - w0
tag = "" if len(sys.argv) < 4 else f"_{cut:g}"
shutil.rmtree(R, ignore_errors=True)
[
    os.makedirs(f"{R}/{q}")
    for q in ("data/TIPS", "data/databases", "data/Atmospheres", "output/ptTables")
]
shutil.copy(f"{M}/data/TIPS/TIPS.dat", f"{R}/data/TIPS/")
Q = np.array(
    [
        [float(a) for a in l.replace(",", " ").split()]
        for l in open(f"{M}/data/TIPS/TIPS.dat").read().splitlines()[1:]
    ]
)
iso = L["iso"] + {1: 0, 2: 9, 5: 45}[mol]
j = int((T - 20) / 2 + 1)
a = (T - (j * 2 + 18)) / 2
q = ((1 - a) * Q[:, j - 1] + a * Q[:, j]) / Q[:, 138]
r = np.zeros(
    len(iso) + 1, dtype=[("v", "<f8"), ("f", "<f4", 5), ("i", "<i4"), ("d", "<f4")]
)
assert r.itemsize == 36
r["v"][-1] = 1e9
r["v"][:-1] = L["v"]
r["f"][:-1, 0] = s296(L["S"], L["v"], L["El"], T, q[iso - 1])
r["f"][:-1, 1] = L["gl"] / P
r["f"][:-1, 3] = L["El"]
r["i"][:-1] = iso * 100 + mol
r["i"][-1] = r["i"][0]
name = {1: "H2O", 2: "CO2", 5: "CO"}[mol]
r.tofile(f"{R}/data/databases/X.{mol:02d}")
open(f"{R}/data/Atmospheres/a.dat", "w").write(
    f"# one level\n1\n 0.0 {P:.8E} {T} 1.0\n"
)
t = []
cpu = []
for _ in range(1 if N > 1e6 else 4):
    a, st, mem, log = child(
        [f"{M}/bin/marfa", name, f"{w0:g}", f"{w1:g}", "X", f"{cut:g}", "ACS", "a.dat"],
        R,
        f"{R}/log.txt",
    )
    assert st == 0 and "Took" in log, log[-2000:]
    t.append(float(log.split("Broadening:")[1].split()[0]) if STEP else a)
    cpu.append(float(log.split("Took:")[1].split()[0]))
    time.sleep(1)
f = sorted(glob.glob(f"{R}/output/ptTables/*/1__.ptbin"))[-1]
k = (
    np.fromfile(f, "<f4").reshape(-1, 20481)
    if os.path.getsize(f) % (20481 * 4) == 0
    else None
)
i0 = int((w0 + 1) / 10)
k = k[i0 - 1 : i0 - 1 + int(round((w1 - w0) / 10))]
x = (w0 + 10 * np.arange(len(k))[:, None] + np.arange(20480) / 2048).ravel()
print(log[-600:])
report(
    c,
    "marfa" + "_step" * STEP + tag,
    x,
    k[:, :-1].ravel().astype(float),
    t,
    N,
    len(iso),
    mem=mem,
    cpu=min(cpu),
)
[
    shutil.rmtree(os.path.dirname(q))
    for q in glob.glob(f"{R}/output/ptTables/*/1__.ptbin")
]
