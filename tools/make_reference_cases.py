"""Writes core/tests/reference_cases.json: cases of every test with the results of the
Python package, which the tests of both packages read (python/tests/test_api.py,
R/ExactCounts/tests/testthat/test-reference.R). tools/sync_core.sh copies the file.

Run it after a change that moves a result on purpose:
    python tools/make_reference_cases.py
"""
import json
import math
import pathlib

import exactcounts as ec

BENFORD = [math.log10(1 + 1 / d) for d in range(1, 10)]
CASES = [
    {"test": "multinomial_test", "x": [3, 9, 8], "p": [0.2, 0.3, 0.5], "stat": "chisq"},
    {"test": "multinomial_test", "x": [3, 9, 8], "p": [0.2, 0.3, 0.5], "stat": "llr"},
    {"test": "multinomial_test", "x": [3, 9, 8], "p": [0.2, 0.3, 0.5], "stat": "prob"},
    {"test": "multinomial_test", "x": [3, 9, 8], "p": [0.2, 0.3, 0.5], "stat": "cressie_read", "lam": -0.5},
    {"test": "multinomial_test", "x": [30, 41, 25, 22, 50, 32], "p": [1 / 6] * 6, "stat": "llr"},
    {"test": "multinomial_test", "x": [40, 0, 0, 0], "p": [0.25] * 4, "stat": "chisq"},
    {"test": "multinomial_test", "x": [70, 41, 52, 48, 55, 39, 47, 50], "p": [1 / 8] * 8,
     "stat": "chisq", "method": "dp"},
    {"test": "table_test", "table": [[3, 1], [1, 3]], "stat": "prob"},
    {"test": "table_test", "table": [[3, 1], [1, 3]], "stat": "prob", "alternative": "less"},
    {"test": "table_test", "table": [[7, 2], [3, 9]], "stat": "prob", "alternative": "greater"},
    {"test": "table_test", "table": [[3, 1, 2], [0, 4, 1], [2, 1, 5]], "stat": "prob"},
    {"test": "table_test", "table": [[3, 1, 2], [0, 4, 1], [2, 1, 5]], "stat": "chisq"},
    {"test": "table_test", "table": [[3, 1, 2], [0, 4, 1], [2, 1, 5]], "stat": "llr"},
    {"test": "table_test", "table": [[5, 2, 7, 1], [3, 6, 2, 8]], "stat": "llr"},
    {"test": "table_test", "table": [[3, 1, 2]], "stat": "prob"},
    {"test": "ks_test", "x": [12, 20, 25, 18, 5], "p": [0.2] * 5},
    {"test": "ks_test", "x": [5, 10, 12, 8, 3], "y": [2, 6, 10, 12, 9]},
    {"test": "cvm_test", "x": [12, 20, 25, 18, 5], "p": [0.2] * 5, "stat": "cvm"},
    {"test": "cvm_test", "x": [12, 20, 25, 18, 5], "p": [0.2] * 5, "stat": "ad"},
    {"test": "cvm_test", "x": [5, 10, 12, 8, 3], "y": [2, 6, 10, 12, 9], "stat": "cvm"},
    {"test": "watson_test", "x": [4, 3, 2, 3, 6, 4, 3], "p": [1 / 7] * 7},
    {"test": "watson_test", "x": [16, 25, 22, 37], "p": [0.25] * 4, "variant": "brown"},
    {"test": "mann_whitney_test", "x": [5, 10, 12, 8, 3], "y": [2, 6, 10, 12, 9]},
    {"test": "mann_whitney_test", "x": [5, 10, 12, 8, 3], "y": [2, 6, 10, 12, 9], "alternative": "less"},
    {"test": "mann_whitney_test", "x": [3, 1, 4, 1, 5, 9, 2, 6], "y": [2, 7, 1, 8, 2, 8, 1, 8]},
    {"test": "barnard_test", "table": [[7, 12], [8, 3]]},
    {"test": "barnard_test", "table": [[7, 12], [8, 3]], "alternative": "less", "pooled": False},
    {"test": "boschloo_test", "table": [[7, 12], [8, 3]]},
    {"test": "boschloo_test", "table": [[7, 12], [8, 3]], "alternative": "greater"},
]


def run(case):
    f = getattr(ec, case["test"])
    kw = {"max_seconds": math.inf}
    for key, name in (("stat", "stat"), ("lam", "lam"), ("y", "y"), ("method", "method"),
                      ("variant", "variant"), ("alternative", "alternative"), ("pooled", "pooled")):
        if key in case:
            kw[name] = case[key]
    if "table" in case:
        return f(case["table"], **kw)
    if case["test"] in ("ks_test", "cvm_test") and "y" in case:
        return f(case["x"], **kw)
    if case["test"] == "mann_whitney_test":
        return f(case["x"], **kw)
    return f(case["x"], case["p"], **kw)


out = []
for case in CASES:
    r = run(case)
    out.append(dict(case, statistic=r.statistic, pvalue=r.pvalue, exact=r.exact))
path = pathlib.Path(__file__).resolve().parents[1] / "core" / "tests" / "reference_cases.json"
path.write_text(json.dumps(out, indent=1) + "\n")
print(f"{path}: {len(out)} cases")
