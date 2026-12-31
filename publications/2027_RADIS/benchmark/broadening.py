"""Time of the broadening step alone for every code: from positions, strengths and widths at T to the absorption on the grid.  broadening.py > broadening.csv
Reads all_codes.csv (first runs) and step_runs.jsonl (runs of 25 Dec that isolate this step). Written by AI [Claude Opus 5.6]
"""

import csv
import json

A = {(r["case"], r["code"]): r for r in csv.DictReader(open("all_codes.csv"))}
S = {}
for l in open("step_runs.jsonl"):
    r = json.loads(l)
    S[r["case"], r["code"]] = r
CUT = dict(
    b1="0.01", b2="0.01", co="0.001", hit="0.001"
)  # HAPI and HAPI2 with lines one grid step wide: all their work except the line shapes
CALC = dict(
    b1=30.3, b2=7.3, co=13.9, hit=19.5
)  # ExoCross: its own timer "Calc", around its sum of lines
DCTR = dict(
    b1=0.694, b2=1.902, co=2.045, hit=3.045
)  # its own timers: Rapid calcs - Set Current State + Rapid solver finalization, best run
HOW = dict(
    exocross_serial_voigt="its own timer around the sum of lines",
    dctr="its own timers without its strengths and widths",
    marfa="timer added around the sum of lines with lines in memory",
    premodit_fixed="lines put on its grids + spectrum",
    exojax_direct="sum of lines called alone; compiled before the clock starts",
    hapi_full="full call - same call with lines one step wide",
    hapi2_full="full call - same call with lines one step wide",
)
print("case,code,broadening_s,rms_pct,estimated,how")
for (c, n), r in A.items():
    if n not in {*HOW, "hapi2_dit", "pyrox_full", "pyexocross_full", "exojax_direct"}:
        continue
    t = float(r["best_s"])
    if n == "exocross_serial_voigt":
        assert 0.9 * t < CALC[c] <= t
        t = CALC[c]
    if n == "dctr":
        assert 0.9 * t < DCTR[c] <= t, (c, t)
        t = DCTR[c]
    if n == "exojax_direct":
        t = S[c, n]["best"]
    if n == "marfa":
        u = S[c, "marfa_step"]["best"]
        assert u < t
        t = u
    if n == "premodit_fixed":
        q = S[c, n]
        t = q["best"] + q["lines_on_grid"]
    if n in ("hapi_full", "hapi2_full"):
        q = S[c, n.replace("full", CUT[c])]
        assert q["lines"] == int(r["lines_summed"])
        t -= q["best"]
        assert t > 0
    s = int(r["lines_in_case"]) / int(r["lines_summed"])
    print(
        f'{c},{n},{t * s:.4g},{r["rms_pct"]},{int(s > 1)},{HOW.get(n, "sum of lines called alone")}'
    )
