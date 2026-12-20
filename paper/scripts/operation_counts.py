#!/usr/bin/env python3
"""Numbers of Figure fig:dpmitm: the operation counts of meet in the middle for tables and of the
Mann-Whitney test, divided by their proved bounds, at p near 0.5.

Reads benchmarks/operation_counts/results/ratios.json (written by analyze.py there);
writes generated/numbers_operation_counts.tex (macros \\Dm..., for math mode).

In ratios.json, each ratio is the operation count divided by the bound, then divided by the
median of its series. "spread" is the largest ratio of a series divided by its smallest ratio.
"""
import json
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
S = json.load(open(REPO / "benchmarks" / "operation_counts" / "results" / "ratios.json"))
OUT = REPO / "paper" / "generated" / "numbers_operation_counts.tex"
LINES = ["% written by paper/scripts/operation_counts.py"]

# Mann-Whitney test, meet in the middle: below this N, the outcomes of probability above e^{-L}
# (L = sum_j log(c_j + 1) + 25 log 10, about 60 to 80) are almost all the outcomes of a group, so
# the count grows faster than the bound; from this N on, the cut e^{-L} acts.
MW_FLAT_FROM = 512


def put(name, value, what):
    assert name.isalpha(), name
    LINES.append(f"\\newcommand{{\\Dm{name}}}{{{value}}} % {what}")


def num(n):
    """An integer for math mode, with a thin space between the groups of 3 digits."""
    return f"{n:,}".replace(",", "\\,")


def fac(x):
    """A factor, with 2 significant digits."""
    return f"{x:.0f}" if x >= 100 else f"{x:.2g}"


P = S["panels"]


def series(key):
    return P[key]["series"]


def n_range(key):
    return min(s["n_min"] for s in series(key)), max(s["n_max"] for s in series(key))


def spread_from(s, n0):
    r = [x for n, x in zip(s["n"], s["ratio"]) if n >= n0]
    return max(r) / min(r)


# ---- 2 x k tables: list entries / (N (1 + log N))^e, e = ceil(k/2)/2
lo, hi = n_range("t2k")
shapes = ", ".join(s["shape"] for s in series("t2k"))
put("TwoNlo", num(lo), f"2 x k tables ({shapes}): smallest N of the figure")
put("TwoNhi", num(hi), "2 x k tables: largest N of the figure")
two = max(s["spread"] for s in series("t2k"))
put("TwoSpread", fac(two), "2 x k tables: largest max/min of the ratio over a series")
# ---- r x c tables: list entries / (N (1 + log N))^e, e = (r-1) ceil(c/2)/2
lo, hi = n_range("rxc")
shapes = ", ".join(s["shape"] for s in series("rxc"))
put("RcNlo", num(lo), f"r x c tables ({shapes}): smallest N of the figure")
put("RcNhi", num(hi), "r x c tables: largest N of the figure")
rc = max(s["spread"] for s in series("rxc"))
put("RcSpread", fac(rc), "r x c tables: largest max/min of the ratio over a series")
# ---- all the tables
put("TabSpread", fac(max(two, rc)), "all the tables of the figure: largest max/min of the ratio over a series")
tab = series("t2k") + series("rxc")
put("TabSlopeLo", f"{min(s['slope'] for s in tab):.2f}",
    "tables: smallest fitted exponent of N of the ratio (least squares of log ratio on log N)")
put("TabSlopeHi", f"{max(s['slope'] for s in tab):.2f}", "tables: largest fitted exponent of N of the ratio")
# ---- Mann-Whitney test, meet in the middle (k <= 6): searches / (N log N)^e, e = ceil(k/2)/2
lo, hi = n_range("mw_mitm")
put("MwNlo", num(lo), "Mann-Whitney, meet in the middle (k = 3, 5): smallest N of the figure")
put("MwNhi", num(hi), "Mann-Whitney, meet in the middle: largest N of the figure")
put("MwSpread", fac(max(s["spread"] for s in series("mw_mitm"))),
    "Mann-Whitney, meet in the middle: largest max/min of the ratio over a series, all N")
put("MwFlatFrom", num(MW_FLAT_FROM), "Mann-Whitney, meet in the middle: smallest N of the flat part")
put("MwFlatSpread", fac(max(spread_from(s, MW_FLAT_FROM) for s in series("mw_mitm"))),
    f"Mann-Whitney, meet in the middle: largest max/min of the ratio over a series, N >= {MW_FLAT_FROM}")
# ---- Mann-Whitney test, dynamic programming (k >= 7): multiply-adds / (N^2 L min(N, sqrt(k N L)))
lo, hi = n_range("mw_dp")
assert all(b > a for s in series("mw_dp") for a, b in zip(s["ratio"], s["ratio"][1:])), "the ratio must increase"
put("DpNlo", num(lo), "Mann-Whitney, dynamic programming (k = 7, 10, 20, 50): smallest N of the figure")
put("DpNhi", num(hi), "Mann-Whitney, dynamic programming: largest N of the figure (k = 7)")
put("DpRiseLo", fac(min(s["spread"] for s in series("mw_dp"))),
    "Mann-Whitney, dynamic programming: smallest increase of the ratio over a series (max/min)")
put("DpRiseHi", fac(max(s["spread"] for s in series("mw_dp"))),
    "Mann-Whitney, dynamic programming: largest increase of the ratio over a series (max/min)")
put("DpLastLo", f"{min(s['last_step'] for s in series('mw_dp')):.2f}",
    "Mann-Whitney, dynamic programming: smallest factor of the ratio at the last doubling of N")
put("DpLastHi", f"{max(s['last_step'] for s in series('mw_dp')):.2f}",
    "Mann-Whitney, dynamic programming: largest factor of the ratio at the last doubling of N")

OUT.write_text("\n".join(LINES) + "\n")
print("\n".join(LINES))
