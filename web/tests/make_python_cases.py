"""Writes web/tests/python_cases.json: results of the Python package exactcounts
for calls with other options than the shared reference cases, and SciPy values
of Fisher's test and the mid-p of 2 x 2 tables (web/src/tables.js). The Node
tests (web/tests/python.test.js, web/tests/tables.test.js) compare the
WebAssembly module and the JavaScript code with them.

Run it after a change that moves a result on purpose (it needs the Python
package of the same version, numpy and scipy):
    python3 web/tests/make_python_cases.py
"""
import json
import math
import pathlib

import numpy as np
from scipy import stats

import exactcounts as ec

INF = math.inf

# ---- calls of the Python package; "args" and "kwargs" as in Python
CALLS = [
    ("multinomial_test", [[3, 9, 8], [0.2, 0.3, 0.5]], {"stat": "cressie_read", "lam": 2 / 3}),
    ("multinomial_test", [[3, 9, 8], [0.2, 0.3, 0.5]], {"stat": "cressie_read", "lam": 1.5}),
    ("multinomial_test", [[315, 108, 101, 32], [9 / 16, 3 / 16, 3 / 16, 1 / 16]], {"stat": "chisq"}),
    ("multinomial_test", [[315, 108, 101, 32], [9 / 16, 3 / 16, 3 / 16, 1 / 16]], {"stat": "prob"}),
    ("multinomial_test", [[5, 8, 9, 8, 10, 20], [1 / 6] * 6], {"stat": "chisq", "method": "mitm"}),
    ("multinomial_test", [[5, 8, 9, 8, 10, 20], [1 / 6] * 6], {"stat": "llr", "method": "bypass"}),
    ("multinomial_test", [[60, 36, 24, 20, 16, 13, 11, 11, 9],
                          [math.log10(1 + 1 / d) for d in range(1, 10)]], {"stat": "chisq"}),
    ("multinomial_test", [[60, 36, 24, 20, 16, 13, 11, 11, 9],
                          [math.log10(1 + 1 / d) for d in range(1, 10)]], {"stat": "llr", "method": "dp"}),
    ("multinomial_test", [[3, 9, 0], [0.4, 0.6, 0.0]], {}),
    ("multinomial_test", [[3, 9, 1], [0.4, 0.6, 0.0]], {}),
    ("multinomial_critical_value", [0.05, [0.25] * 4, 40], {}),
    ("multinomial_critical_value", [0.01, [9 / 16, 3 / 16, 3 / 16, 1 / 16], 100], {"stat": "llr"}),
    ("multinomial_power", [[0.4, 0.2, 0.2, 0.2], [0.25] * 4, 40], {}),
    ("multinomial_power", [[0.5, 0.2, 0.2, 0.1], [9 / 16, 3 / 16, 3 / 16, 1 / 16], 100], {"alpha": 0.01, "stat": "prob"}),
    ("multinomial_cdf", [7.8, [0.25] * 4, 40], {}),
    ("table_test", [[[1, 2, 1, 0], [3, 3, 6, 1], [10, 10, 14, 9], [6, 7, 12, 11]]], {}),
    ("table_test", [[[1, 2, 1, 0], [3, 3, 6, 1], [10, 10, 14, 9], [6, 7, 12, 11]]], {"stat": "chisq"}),
    ("table_test", [[[9, 3], [4, 8]]], {}),
    ("table_test", [[[9, 3], [4, 8]]], {"stat": "chisq"}),
    ("table_test", [[[9, 3], [4, 8]]], {"stat": "llr"}),
    ("table_test", [[[9, 3], [4, 8]]], {"alternative": "greater"}),
    ("table_test", [[[3, 0, 2], [1, 0, 4], [0, 0, 0]]], {}),
    ("table_test", [[[3, 2], [1, 4], [2, 6]]], {"stat": "chisq"}),
    ("table_test", [[[5, 2, 7, 1, 4], [3, 6, 2, 8, 1]]], {"stat": "prob"}),
    ("ks_test", [[5, 10, 12, 8, 3], [0.1, 0.2, 0.4, 0.2, 0.1]], {}),
    ("cvm_test", [[5, 10, 12, 8, 3], [0.1, 0.2, 0.4, 0.2, 0.1]], {"weights": "p"}),
    ("cvm_test", [[5, 10, 12, 8, 3], [0.1, 0.2, 0.4, 0.2, 0.1]], {"stat": "ad"}),
    ("cvm_test", [[12, 20, 25, 18, 5], [0.2] * 5], {"stat": "cvm", "method": "binning", "grid": 500}),
    ("watson_test", [[4, 3, 2, 3, 6, 4, 3], [1 / 7] * 7], {"variant": "brown"}),
    ("mann_whitney_test", [[5, 10, 12, 8, 3], [2, 6, 10, 12, 9]], {"alternative": "greater"}),
    ("mann_whitney_test", [[3, 1, 4, 1, 5, 9, 2, 6, 5, 3], [2, 7, 1, 8, 2, 8, 1, 8, 2, 8]], {"alternative": "less"}),
    ("barnard_test", [[[9, 4], [3, 8]]], {}),
    ("barnard_test", [[[9, 4], [3, 8]]], {"pooled": False, "n": 64}),
    ("boschloo_test", [[[9, 4], [3, 8]]], {"alternative": "less"}),
]


def call(name, args, kwargs):
    f = getattr(ec, name)
    kw = dict(kwargs)
    if name in ("multinomial_test", "table_test", "ks_test", "cvm_test", "watson_test",
                "mann_whitney_test", "barnard_test", "boschloo_test"):
        kw.setdefault("max_seconds", INF)
    r = f(*args, **kw)
    if isinstance(r, float):
        return {"value": r}
    return {"statistic": r.statistic, "pvalue": r.pvalue, "p_lower": r.p_lower,
            "p_upper": r.p_upper, "exact": r.exact, "method": r.method}


calls = [{"fn": name, "args": args, "kwargs": kwargs, "result": call(name, args, kwargs)}
         for name, args, kwargs in CALLS]

outcomes = ec.multinomial_outcomes([0.2, 0.3, 0.5], 30, eps=1e-6)
expectation = ec.multinomial_expectation(lambda x: x[0] > max(x[1:]), [0.4, 0.35, 0.25], 50)

# ---- SciPy values of Fisher's test and the mid-p of 2 x 2 tables
fisher22 = []
for t in ([[9, 3], [4, 8]], [[3, 1], [1, 3]], [[7, 2], [3, 9]], [[12, 0], [0, 12]], [[50, 1], [48, 3]]):
    a = np.array(t)
    # mid-p by enumeration, with the tolerance of fisher.test
    r1, c1, n = int(a[0].sum()), int(a[:, 0].sum()), int(a.sum())
    h = stats.hypergeom(n, c1, r1)
    lo, hi = max(0, r1 + c1 - n), min(r1, c1)
    pr = [h.pmf(x) for x in range(lo, hi + 1)]
    po = h.pmf(int(a[0, 0]))
    fisher22.append({"table": t, "fisher": float(stats.fisher_exact(a)[1]),
                     "midp": float(sum(q for q in pr if q < po * (1 - 1e-7)) +
                                   0.5 * sum(q for q in pr if abs(q - po) <= po * 1e-7))})

out = {"version": ec.__version__, "calls": calls,
       "outcomes": {"p": [0.2, 0.3, 0.5], "n": 30, "eps": 1e-6, "count": len(outcomes[0]),
                    "mass": outcomes[2]},
       "expectation": list(expectation), "fisher22": fisher22}


def finite(v):
    """JSON has no Infinity: an infinite float becomes the string "Infinity"."""
    if isinstance(v, float) and math.isinf(v):
        return "Infinity" if v > 0 else "-Infinity"
    if isinstance(v, dict):
        return {k: finite(w) for k, w in v.items()}
    if isinstance(v, (list, tuple)):
        return [finite(w) for w in v]
    return v


path = pathlib.Path(__file__).resolve().parent / "python_cases.json"
path.write_text(json.dumps(finite(out), indent=1, allow_nan=False) + "\n")
print(f"{path}: {len(calls)} calls")
