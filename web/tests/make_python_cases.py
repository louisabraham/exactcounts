"""Writes web/tests/python_cases.json: results of the Python package exactcounts
for calls with other options than the shared reference cases, and SciPy values
for the approximate p-values of the page (web/src/approx.js). The Node tests
(web/tests/python.test.js, web/tests/approx.test.js) compare the WebAssembly
module and the JavaScript code with them.

Run it after a change that moves a result on purpose (it needs the Python
package of the same version, numpy and scipy):
    python3 web/tests/make_python_cases.py
"""
import json
import math
import pathlib
import warnings

import numpy as np
from scipy import integrate, special, stats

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

# ---- SciPy values of the approximations
def chi2_logsf(x, df):
    v = float(stats.chi2.logsf(x, df))
    if v == -math.inf and df == 3:  # below 1e-308: Q(3/2, y) = exp(-y) (2 sqrt(y / pi) + erfcx(sqrt(y)))
        y = x / 2
        v = -y + math.log(2 * math.sqrt(y / math.pi) + float(special.erfcx(math.sqrt(y))))
    return v


chi2 = [{"x": x, "df": df, "p": float(stats.chi2.sf(x, df)), "logp": chi2_logsf(x, df)}
        for x, df in [(0.47, 3), (7.81, 3), (13.4, 5), (2.15, 2), (50.0, 1), (300.0, 8), (2000.0, 3),
                      (0.001, 1), (1e-6, 4), (25.0, 30), (100.0, 100)]]
tables = []
for t in ([[9, 3], [4, 8]], [[3, 1], [1, 3]], [[7, 2], [3, 9]], [[12, 0], [0, 12]], [[50, 1], [48, 3]],
          [[1, 2, 1, 0], [3, 3, 6, 1], [10, 10, 14, 9], [6, 7, 12, 11]], [[3, 1, 2], [0, 4, 1], [2, 1, 5]]):
    a = np.array(t)
    plain = stats.chi2_contingency(a, correction=False)
    g = stats.chi2_contingency(a, correction=False, lambda_="log-likelihood")
    row = {"table": t, "x2": float(plain[0]), "x2p": float(plain[1]), "df": int(plain[2]),
           "g": float(g[0]), "gp": float(g[1])}
    if a.shape == (2, 2):
        yates = stats.chi2_contingency(a, correction=True)
        row.update(yates=float(yates[0]), yatesp=float(yates[1]),
                   fisher=float(stats.fisher_exact(a)[1]))
        # mid-p by enumeration, with the tolerance of fisher.test
        r1, c1, n = int(a[0].sum()), int(a[:, 0].sum()), int(a.sum())
        h = stats.hypergeom(n, c1, r1)
        lo, hi = max(0, r1 + c1 - n), min(r1, c1)
        pr = [h.pmf(x) for x in range(lo, hi + 1)]
        po = h.pmf(int(a[0, 0]))
        row["midp"] = float(sum(q for q in pr if q < po * (1 - 1e-7)) +
                            0.5 * sum(q for q in pr if abs(q - po) <= po * 1e-7))
    tables.append(row)

kolmogorov = [{"x": x, "p": float(stats.kstwobign.sf(x))} for x in (0.3, 0.6, 0.9, 1.0, 1.36, 2.0, 3.5)]

mw = []
for x, y in (([5, 10, 12, 8, 3], [2, 6, 10, 12, 9]), ([3, 1, 4, 1, 5], [2, 7, 1, 8, 2]), ([0, 2, 9], [6, 3, 1])):
    ox = np.repeat(np.arange(len(x)), x)
    oy = np.repeat(np.arange(len(y)), y)
    r = stats.mannwhitneyu(ox, oy, method="asymptotic", use_continuity=True)
    mw.append({"x": x, "y": y, "U": float(r.statistic), "p": float(r.pvalue)})


# limit laws of weighted chi-squared sums: Imhof's integral, by quadrature over
# each period of the oscillation, up to U, then the first term of the tail
# (an integration by parts). quad over [0, inf) is not accurate here.
def imhof(lams, x):
    lams = np.asarray(lams, float)

    def theta(u):
        return 0.5 * np.sum(np.arctan(lams * u)) - 0.5 * x * u

    def g(u):
        return 1 / (u * np.prod((1 + lams ** 2 * u ** 2) ** 0.25))

    per = 4 * math.pi / x
    tot, a = 0.0, 0.0
    while True:
        with warnings.catch_warnings():  # roundoff near 1e-15: far below the tolerance of the tests
            warnings.simplefilter("ignore", integrate.IntegrationWarning)
            v, _ = integrate.quad(lambda u: math.sin(theta(u)) * g(u), a, a + per, epsabs=1e-15,
                                  epsrel=1e-13, limit=200)
        tot, a = tot + v, a + per
        dth = 0.5 * np.sum(lams / (1 + lams ** 2 * a ** 2)) - 0.5 * x
        if a * min(lams) > 20 and g(a) / (a * dth ** 2) < 1e-14:
            return 0.5 + (tot + g(a) * math.cos(theta(a)) / dth) / math.pi


def weights(p, stat):  # eigenvalues of S M S with numpy, as an independent check
    p = np.asarray(p, float)
    k = len(p)
    P = np.cumsum(p)[:k - 1]
    t = ((p + np.roll(p, -1)) / 2)[:k - 1]
    Sig = np.minimum.outer(P, P) * (1 - np.maximum.outer(P, P))
    if stat == "watson":
        M = np.diag(t) - np.outer(t, t)
    elif stat == "ad":
        M = np.diag(t / (P * (1 - P)))
    else:
        M = np.diag(t)
    w, V = np.linalg.eigh(Sig)
    S = V @ np.diag(np.sqrt(np.clip(w, 0, None))) @ V.T
    return sorted(float(v) for v in np.linalg.eigvalsh(S @ M @ S) if v > 1e-13)


limit_laws = []
for p, stat, x in (([0.2] * 5, "cvm", 0.46), ([0.2] * 5, "ad", 2.5), ([1 / 7] * 7, "watson", 0.18),
                   ([0.1, 0.2, 0.4, 0.2, 0.1], "cvm", 0.12), ([0.1, 0.2, 0.4, 0.2, 0.1], "ad", 0.9),
                   ([0.25] * 4, "watson", 0.05), ([0.2] * 5, "cvm", 1.6), ([0.2] * 5, "ad", 9.0),
                   ([0.5, 0.3, 0.2], "cvm", 0.3), ([0.2] * 5, "ad", 22.0)):
    lam = weights(p, stat)
    limit_laws.append({"p": p, "stat": stat, "x": x, "weights": lam, "pvalue": imhof(lam, x)})

out = {"version": ec.__version__, "calls": calls,
       "outcomes": {"p": [0.2, 0.3, 0.5], "n": 30, "eps": 1e-6, "count": len(outcomes[0]),
                    "mass": outcomes[2]},
       "expectation": list(expectation),
       "chi2": chi2, "tables": tables, "kolmogorov": kolmogorov, "mann_whitney": mw,
       "limit_laws": limit_laws}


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
