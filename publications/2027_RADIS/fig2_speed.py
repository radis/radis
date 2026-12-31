"""Figure 2: time of the line shape step against the number of lines.

python fig2_speed.py ["processor and memory, written in the legend"]
"""

import sys
import time

import numpy as np
import pandas as pd
from draw import COLOR, plt, save
from methods import factory, lbl, radis_lineshape

from radis.test.utils import setup_test_line_databases

setup_test_line_databases()
rng = np.random.default_rng(0)


# Written by AI [Claude Opus 5.6]
def best_time(f):
    f()  # first call not counted: it compiles the code
    t = []
    for _ in range(8):
        t0 = time.perf_counter()
        f()
        t.append(time.perf_counter() - t0)
    return min(t)


sf = {"LDM": factory("simple", 2000, 2300), "Ladder": factory("ladder", 2000, 2300)}
for f in sf.values():
    f.eq_spectrum(Tgas=700, pressure=1)  # prepares the grid
N = 10 ** np.arange(1, 7)
t = {"LBL": [], "LDM": [], "Ladder": []}
for n in N:
    lines = pd.DataFrame(
        dict(
            shiftwav=np.sort(rng.uniform(2000, 2300, n)),
            S=10 ** rng.uniform(-24, -19, n),
            hwhm_lorentz=rng.uniform(0.03, 0.1, n),
            hwhm_gauss=rng.uniform(0.002, 0.003, n),
        )
    )
    # LBL time is proportional to N: measured on 1000 lines at most, over the whole range
    some = lines[:: max(1, n // 1000)]
    t["LBL"].append(best_time(lambda: lbl(sf["LDM"].wavenumber, some)) * n / len(some))
    for name, f in sf.items():
        t[name].append(best_time(lambda: radis_lineshape(f, lines)))
    print(n, {k: float(round(1e3 * x[-1], 2)) for k, x in t.items()}, "ms", flush=True)

fig, ax = plt.subplots(figsize=(3.5, 2.8), layout="constrained")
for (name, y), marker in zip(t.items(), "so^"):
    ax.loglog(N, y, marker + "-", color=COLOR[name], ms=3.5, mfc="white", label=name)
ax.set(xlabel="Number of lines", ylabel="Time (s)")
ax.legend(title="\n".join(sys.argv[1:]), title_fontsize=7)
save(fig, "fig2_speed")
