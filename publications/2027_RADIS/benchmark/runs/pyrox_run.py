"""pyROX: its line sum LineProfileHelper.calculate_line_profiles, unmodified, with our lines. Not used: its coarser grid for wide lines and its rescaling of strengths after the cut.  pyrox_run.py <case> <n> <full|cut in cm-1>"""

from types import SimpleNamespace

from common import *
from pyROX.line_by_line.lbl import LineProfileHelper as H

c, n, cut = sys.argv[1], int(sys.argv[2]), sys.argv[3]
L, w0, w1, h, T, P, mol, N = load(c, n)
W = int(round((w1 - w0) / h))
x = w0 + h * np.arange(W)
t = []
o = H()
o.delta_nu = h
q = np.sqrt(np.log(2))
for _ in range(2):
    a = time.perf_counter()
    k = o.calculate_line_profiles(
        L["v"],
        L["S"],
        L["gl"],
        L["gg"] / q,
        x,
        w1 - w0 if cut == "full" else float(cut),
        h,
    )
    t.append(time.perf_counter() - a)
    if t[0] > 600:
        break
report(c, "pyrox_" + cut, x, k, t, N, len(L["v"]), version="203cc5e")
