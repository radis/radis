"""PyExoCross 1.1.23: its line sum cross_section_HumlicekVoigt (its fast Voigt), unmodified, with our lines, on the processor.  pyexocross_run.py <case> <n> <full|cut in cm-1>"""

from common import *
from pyexocross.calculation.calculate_cross_section import (
    cross_section_HumlicekVoigt as f,
)

c, n, cut = sys.argv[1], int(sys.argv[2]), sys.argv[3]
L, w0, w1, h, T, P, mol, N = load(c, n)
W = int(round((w1 - w0) / h))
x = w0 + h * np.arange(W)
t = []
for _ in range(2):
    a = time.perf_counter()
    k = f(x, L["v"], L["gg"], L["gl"], L["S"], "None" if cut == "full" else float(cut))
    t.append(time.perf_counter() - a)
    if t[0] > 600:
        break
report(c, "pyexocross_" + cut, x, k, t, N, len(L["v"]), version="1.1.23")
