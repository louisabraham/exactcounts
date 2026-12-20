"""Time and relative error of our tool and of the existing tool on the small-p cases.

Reads results/cases.json (make_cases.py). For each case: our tool
(exactcounts.multinomial_test(x, p, "chisq") or table_test(table, "prob")),
and the existing tool (ExactMultinom 0.1.3, multinom.test(..., stat = "Chisq",
method = "exact", theta = 0)$pvals_ex[2]; or fisher.test with the smallest
workspace that works). The protocol of ../tools.py: one process per call,
_timed in Python, bench() in R, a limit of 10 s. The calls run one at a time.
The relative error is |p_tool - p_exact| / p_exact, with p_exact from the
enumeration.

Writes results/timing.json. usage: python3 time_cases.py   (about 2 min)
"""
import json
import math
import os
import time

from common import RESULTS, rel_err
from tools import _ours, r_expr, run_python, run_r


def finite(p):
    """status "wrong" of tools.run_r: a p-value below 0 or above 1; its error is still measured."""
    return p is not None and math.isfinite(p)


def uptime():
    return os.popen("uptime").read().strip()


def main():
    cases = json.load(open(os.path.join(RESULTS, "cases.json")))["cases"]
    rows = []
    loads = [uptime()]
    t0 = time.time()
    for c in cases:
        if c["family"] == "gof":
            data = dict(x=c["obs"], p=c["pi"])
            fam = "gof"
        else:
            data = dict(table=c["obs"])
            fam = "rxc"
        ours = run_python(_ours, (fam, data))
        ex = run_r(*r_expr(fam, data))
        row = dict(family=c["family"], shape=c["shape"], n=c["n"], target=c["target"], obs=c["obs"],
                   p_exact=c["ref"]["p"], ours=ours, existing=ex,
                   err_ours=rel_err(ours["p"], c["ref"]["p"]) if finite(ours["p"]) else None,
                   err_existing=rel_err(ex["p"], c["ref"]["p"]) if finite(ex["p"]) else None)
        rows.append(row)
        print(f"{c['family']} {c['shape']} n={c['n']} p={float(c['ref']['p']):.3g}: "
              f"ours {ours['t']} s err {row['err_ours']}; existing {ex['status']} {ex['t']} s err {row['err_existing']}",
              flush=True)
        if len(rows) == len(cases) // 2:
            loads.append(uptime())
    loads.append(uptime())
    with open(os.path.join(RESULTS, "timing.json"), "w") as f:
        json.dump(dict(rows=rows, uptime=loads, seconds=time.time() - t0,
                       note="one call at a time; times in seconds"), f, indent=1)


if __name__ == "__main__":
    main()
