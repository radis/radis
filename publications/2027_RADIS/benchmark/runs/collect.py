"""runs.jsonl + score_*.json -> code_comparison.csv ; zoom window of every spectrum with the exact sum at its own points -> zoom.npz"""

import csv

from common import *
from exact import exact

R = {}
for l in open(f"{D}/runs.jsonl"):
    r = json.loads(l)
    R[r["case"], r["code"]] = r  # last run wins
S = {c: json.load(open(f"{D}/score_{c}.json")) for c in ("b1", "b2", "co", "hit")}
cols = "case code version points lines_summed lines_in_case runs first_s best_s setup_s own_timer_s whole_call_s peak_memory_MB rms_pct max_pct median_pct mean_pct max_over_peak_pct rms_strong_pct scored_every processor date".split()
with open(f"{D}/code_comparison.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(cols)
    for (c, n), r in sorted(R.items()):
        s = S[c].get(n, {})
        assert s, (c, n)
        g = lambda x: "" if x is None else (f"{x:.5g}" if isinstance(x, float) else x)
        w.writerow(
            [
                g(x)
                for x in (
                    c,
                    n,
                    r.get("version"),
                    r["points"],
                    r["lines"],
                    r.get("of", r["lines"]),
                    r["n"],
                    r["first"],
                    r["best"],
                    r.get("setup"),
                    r.get("cpu"),
                    r.get("whole"),
                    float(r["mem"]),
                    s["rms"],
                    s["max"],
                    s["median"],
                    s["mean"],
                    s["peak"],
                    s["rms_strong"],
                    s["stride"],
                    "Graviton3 1 thread",
                    "2026-12-22",
                )
            ]
        )
Z = {}
for c, a, b in (
    ("b1", 640, 646),
    ("b2", 1650, 1662),
    ("co", 2150, 2152),
    ("hit", 2350, 2350.4),
):
    L0 = load(c)[0]
    for cc, n in R:
        if cc != c or n not in (
            "ldm",
            "ladder",
            "ladder_voigt",
            "dctr",
            "premodit_fixed",
            "marfa",
            "hapi_full",
            "exocross_voigt",
        ):
            continue
        if n == "hapi_full" and R[cc, n]["lines"] < R[cc, n]["of"]:
            continue
        o = np.load(f"{D}/out_{c}_{n}.npz")
        q = (o["x"] >= a) & (o["x"] <= b)
        L = [o[u] if "v" in o else L0[u] for u in ("v", "S", "gl", "gg")]
        Z[f"{c}|{n}"] = np.array([o["x"][q], o["k"][q], exact(*L, o["x"][q])])
np.savez(f"{D}/zoom.npz", **Z)
print("rows", len(R), "zooms", len(Z), "COLLECTED")
