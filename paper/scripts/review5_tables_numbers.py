#!/usr/bin/env python3
"""Numbers of the measurements of experiments/bench/review5_tables (review 5).

(a) 2 x 4 and 2 x 5 tables: the last-level bypass against meet in the middle, on the same tables
    (Section 3.1, after Proposition prop:t23).
(b) Meet in the middle for tables with and without the bounds that prune the lists (Section 3.3,
    "Bounds that prune the lists").

Reads experiments/bench/review5_tables/results/summary.json (written by analyze.py there);
writes generated/numbers_review5tables.tex (macros \\Rt..., for math mode).

A speed ratio is the time of the bypass divided by the time of meet in the middle (above 1: meet
in the middle is faster), median over the 3 cases of each point. A factor of part (b) is the value
of a setting divided by the value with both bounds, at the largest N that both settings end
(median over the 3 cases).
"""
import json
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
S = json.load(open(REPO / "experiments" / "bench" / "review5_tables" / "results" / "summary.json"))
OUT = REPO / "paper" / "generated" / "numbers_review5tables.tex"
LINES = ["% written by paper/scripts/review5_tables_numbers.py"]
K = {4: "Four", 5: "Five"}
STAT = {"prob": "Prob", "chisq": "Chisq"}
SHAPE = {"2x6": "TwoSix", "3x4": "ThreeFour", "3x6": "ThreeSix", "4x4": "FourFour"}
FROM_N = 4096  # the speed ratios are taken over the N from this value on


def put(name, value, what):
    assert name.isalpha(), name
    LINES.append(f"\\newcommand{{\\Rt{name}}}{{{value}}} % {what}")


def num(n):
    """An integer for math mode, with a thin space between the groups of 3 digits."""
    return f"{int(n):,}".replace(",", "\\,")


def fac(x):
    """A factor, with 2 significant digits."""
    return f"{x:.0f}" if x >= 100 else f"{x:.2g}"


def ex(x):
    return f"{x:.2f}"


def sci(x):
    m, e = f"{x:.1e}".split("e")
    return f"{m} \\times 10^{{{int(e)}}}"


# ------------------------------------------------------------ (a) bypass against meet in the middle
A = S["pair"]
for k, kn in K.items():
    for st, sn in STAT.items():
        ser = [v for key, v in A.items() if key.startswith(f"{k}|{st}|")]
        r = [p["ratio"] for v in ser for p in v["points"] if p["n"] >= FROM_N]
        put(f"Ratio{kn}{sn}Lo", fac(min(r)), f"2 x {k}, {st}: time of the bypass / time of meet in the middle, "
            f"smallest over p near 0.5, 1e-3, 1e-8 and N >= {FROM_N}")
        put(f"Ratio{kn}{sn}Hi", fac(max(r)), "the same, largest")
        nl = max(v["n_last"] for v in ser)
        put(f"Nmax{kn}{sn}", num(nl), f"2 x {k}, {st}: largest N measured (all 3 cases, both methods)")
    for meth, mn in (("bypass", "Bypass"), ("mitm", "Mitm")):
        for q, qn in (("t", "Time"), ("work", "Work")):
            e = [v["exponents"][f"{q}_{meth}"] for key, v in A.items() if key.startswith(f"{k}|")]
            put(f"Exp{qn}{mn}{kn}Lo", ex(min(e)), f"2 x {k}: fitted exponent of N of the {q} of {meth} "
                "(last 4 points), smallest over the statistics and levels")
            put(f"Exp{qn}{mn}{kn}Hi", ex(max(e)), "the same, largest")
# where the bypass is faster: 2 x 4 only, small p and large N (since the cache of the column terms
# of the bypass, December 2026: before it, only X^2)
bf = [(v["bypass_faster_from"], key) for key, v in A.items() if v["bypass_faster_from"]]
assert all(key.startswith("4|") and not key.endswith("|0.5") for _, key in bf), bf
put("BypassFasterFourN", num(min(n for n, _ in bf)), "2 x 4, p near 1e-3 or 1e-8: the bypass is faster in the "
    "3 cases from this N on (smallest over the statistics and the levels; never at p near 0.5)")
put("BypassGainFour", fac(max(1 / p["ratio"] for key, v in A.items() if key.startswith("4|") for p in v["points"])),
    "2 x 4: largest factor by which the bypass is faster")
put("MitmGainFour", fac(max(p["ratio"] for key, v in A.items() if key.startswith("4|") for p in v["points"])),
    "2 x 4: largest factor by which meet in the middle is faster")
put("MitmFasterFiveFromN", num(max(v["mitm_faster_from"] for key, v in A.items() if key.startswith("5|"))),
    "2 x 5: meet in the middle is faster in all the cases from this N on (all the N measured)")
# meet in the middle at its memory limit (a certified bound, not the exact p), bypass exact
st = S["pair_agree"]["mitm_memory_stops"]
for k, kn in K.items():
    s = [d for d in st if d["k"] == k]
    if s:
        n0 = min(d["n"] for d in s)
        put(f"MemStop{kn}N", num(n0), f"2 x {k}, X^2: smallest N where meet in the middle stops at its memory limit")
        put(f"MemStop{kn}BypassSec", f"{max(d['t_bypass'] for d in s if d['n'] == n0):.0f}",
            "the same N: time of the bypass, which gives the exact p (s, largest over the cases)")
# agreement of the two p-values
ag = S["pair_agree"]
put("AgreeN", num(ag["n_agree"]), "the two methods agree within 1e-9 (relative) up to this N, all the pairs")
put("AgreeMaxAbove", sci(ag["max_rel_above"]), "largest relative difference above this N (2 x 4, probability)")
put("AgreeChisqMax", sci(max(v for key, v in ag["max_rel_by"].items() if key.endswith("chisq"))),
    "largest relative difference for X^2, all N")

# ------------------------------------------------------------ (b) bounds that prune the lists
B, F = S["bounds"], S["bounds_factor"]
main = {key: v for key, v in F.items() if key.split("|")[2] in ("0.5", "0.001")}
for sh, shn in SHAPE.items():
    for bo, bn in (("1", "NoLower"), ("3", "Neither")):
        f = [v for key, v in main.items() if key.startswith(f"{sh}|") and key.endswith(f"|{bo}")]
        for q, qn in (("time", "Time"), ("trans", "Trans"), ("entries", "Entries"), ("nodes", "Nodes")):
            put(f"{bn}{qn}{shn}Lo", fac(min(v[q] for v in f)), f"{sh}: {q} without the lower bound"
                f"{' (and without the upper bound)' if bo == '3' else ''} / {q} with both bounds, smallest over "
                "the statistics and p near 0.5, 1e-3")
            put(f"{bn}{qn}{shn}Hi", fac(max(v[q] for v in f)), "the same, largest")
        nr = [v["n_max_default"] / v["n_max"] for v in f]
        put(f"{bn}Nmax{shn}Lo", fac(min(nr)), f"{sh}: largest N ended with both bounds / without "
            f"{'any bound' if bo == '3' else 'the lower bound'}, smallest over the statistics and levels")
        put(f"{bn}Nmax{shn}Hi", fac(max(nr)), "the same, largest")
    for bo, bn in (("0", "Both"), ("1", "NoLower")):
        for q, qn in (("t", "Time"), ("trans", "Trans"), ("entries", "Entries")):
            e = [v["exponents"][q] for key, v in B.items()
                 if key.startswith(f"{sh}|") and key.endswith(f"|{bo}") and key.split("|")[2] in ("0.5", "0.001")]
            put(f"Exp{qn}{bn}{shn}Lo", ex(min(e)), f"{sh}, {'both bounds' if bo == '0' else 'no lower bound'}: "
                f"fitted exponent of N of the {q} (last 4 points), smallest over the statistics and levels")
            put(f"Exp{qn}{bn}{shn}Hi", ex(max(e)), "the same, largest")
fl = [v for key, v in main.items() if key.endswith("|1")]
put("NoLowerTimeLo", fac(min(v["time"] for v in fl)), "all shapes: time without the lower bound / with both, smallest")
put("NoLowerTimeHi", fac(max(v["time"] for v in fl)), "the same, largest")
fu = [v for key, v in main.items() if key.endswith("|2")]
put("NoUpperTimeLo", f"{min(v['time'] for v in fu):.2f}", "all shapes, p near 0.5 and 1e-3: time without the upper "
    "bound / with both, smallest")
put("NoUpperTimeHi", f"{max(v['time'] for v in fu):.2f}", "the same, largest")
dc = max(abs(v[q] - 1) for v in fu for q in ("entries", "nodes", "trans"))
put("NoUpperCountChange", f"{dc:.0f}" if dc == 0 else sci(dc), "the same: largest relative change of the entries, "
    "nodes or transitions (0: the upper bound drops nothing)")
fs = [v for key, v in F.items() if key.endswith("|2") and key.split("|")[2] in ("1e-08", "1e-30")]
if fs:
    put("NoUpperSmallPWorkHi", f"{max(v['work'] for v in fs):.2f}", "2 x 6 and 3 x 4, p near 1e-8 and 1e-30: "
        "operations without the upper bound / with both, largest")
    put("NoUpperSmallPTimeHi", f"{max(v['time'] for v in fs):.2f}", "the same: time, largest")
ag = S["bounds_agree"]
uc = ag["upper_calls"]
put("NoUpperCalls", num(uc["calls"]), "calls with and without the upper bound on the same case (all shapes, levels, N)")
put("NoUpperChanged", num(uc["changed"]), "of these, the calls where a count (operations, entries, nodes, transitions) changes")
put("NoUpperWorkMax", f"{uc['max_work']:.2f}", "largest ratio of the operations, without / with the upper bound, one call")
put("NoUpperEntriesMax", f"{uc['max_entries_total']:.2f}", "the same for the list entries")
put("BoundsAgreeMax", sci(ag["max_rel"]), "largest relative difference of p between a setting and both bounds")

# wide check before the removal of the upper bound (experiments/bench/review5_tables/upper_bound_wide.py)
WIDE = REPO / "experiments" / "bench" / "review5_tables" / "results" / "upper_bound_wide.json"
if WIDE.exists():
    rows = json.load(open(WIDE))
    ok = [d for d in rows if d["0"].get("status") == "ok" and d["2"].get("status") == "ok" and d["0"]["t"] > 2e-3]
    rat = sorted(d["2"]["t"] / d["0"]["t"] for d in ok)
    put("WideUbCases", num(len(ok)), "wide check: cases where both settings end, with a time above 2 ms")
    put("WideUbShapes", len({tuple(d["shape"]) for d in ok}), "wide check: shapes")
    put("WideUbRatioLo", f"{rat[0]:.2f}", "wide check: time without the upper bound / with it, smallest")
    put("WideUbRatioHi", f"{rat[-1]:.2f}", "the same, largest")
    put("WideUbRatioMed", f"{rat[len(rat) // 2]:.2f}", "the same, median")

OUT.write_text("\n".join(LINES) + "\n")
print(f"{OUT}: {len(LINES) - 1} macros")
