"""Times (opt_runs.jsonl) and errors (score_<case>.json) of the RADIS runs -> radis_opt.csv. Written by AI [Claude Opus 5.6]"""

import csv
import json
import sys

out = csv.writer(sys.stdout, lineterminator="\n")
out.writerow(
    "case code points lines runs best_s peak_memory_MB rms_pct max_pct rms_strong_pct".split()
)
runs = {}
for line in open("opt_runs.jsonl"):
    r = json.loads(line)
    runs.setdefault((r["case"], r["code"]), []).append(r)
for (case, code), r in sorted(runs.items()):
    best = min(r, key=lambda q: q["best"])
    s = json.load(open(f"score_{case}.json"))[code]
    out.writerow(
        [
            case,
            code,
            r[0]["points"],
            r[0]["lines"],
            sum(q["n"] for q in r),
            f"{best['best']:.5g}",
            f"{best['mem']:.0f}",
            *(f"{s[k]:.4g}" for k in ("rms", "max", "rms_strong")),
        ]
    )
