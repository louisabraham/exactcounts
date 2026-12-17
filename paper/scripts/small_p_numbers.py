#!/usr/bin/env python3
"""Numbers of the small-p experiments: time and relative error at small p, the
correctness sweep of the multinomial tests, and the check of the differences
between the two tools of the benchmark.

Reads experiments/bench/small_p/results/ (cases.json, timing.json, sweep.json,
frontier_check.json, and exact_gof_big.json if it is there); writes
generated/numbers_smallp.tex (macros \\Sp...; the comment of each macro says
"math" for the macros that need math mode) and generated/table_smallp.tex (a
booktabs tabular).
"""
import json
import math
import re
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
RES = REPO / "experiments" / "bench" / "small_p" / "results"
OUT = REPO / "paper" / "generated" / "numbers_smallp.tex"
TAB = REPO / "paper" / "generated" / "table_smallp.tex"
CASES = json.load(open(RES / "cases.json"))["cases"]
TIMING = json.load(open(RES / "timing.json"))
SWEEP = json.load(open(RES / "sweep.json"))["summary"]
FC = json.load(open(RES / "frontier_check.json"))
BIG = json.load(open(RES / "exact_gof_big.json")) if (RES / "exact_gof_big.json").exists() else []
LINES = ["% written by paper/scripts/small_p_numbers.py"]


def put(name, value, what, math_mode):
    assert name.isalpha(), name
    LINES.append(f"\\newcommand{{\\Sp{name}}}{{{value}}} % {'math' if math_mode else 'text'}: {what}")


def sci(x, d=1):
    """x for math mode: m \\times 10^{e}, with d significant digits."""
    if x < 0:
        return "-" + sci(-x, d)
    e = math.floor(math.log10(x))
    m = round(x / 10 ** e, d - 1)
    if m >= 10:
        m, e = m / 10, e + 1
    if d == 1 and m == 1:
        return f"10^{{{e}}}"
    ms = f"{m:.{d - 1}f}"
    return f"{ms} \\times 10^{{{e}}}"


def cell_err(x, p_tool):
    if p_tool is not None and p_tool < 0:
        return "$p<0$"
    e = math.floor(math.log10(x))
    m = round(x / 10 ** e)
    if m >= 10:
        m, e = 1, e + 1
    return f"${m}{{\\cdot}}10^{{{e}}}$"


def cell_ms(t):
    """Milliseconds, two significant digits (0.065, 8.0, 25, 151)."""
    v = 1000 * t
    return f"{v:#.2g}" if v < 10 else f"{v:.0f}"


def load(s):
    return float(re.search(r"load averages?: ([\d.]+)", s).group(1))


rows = TIMING["rows"]
mult = [r for r in rows if r["family"] == "gof"]
tabs = [r for r in rows if r["family"] != "gof"]


def at(r_list, target):
    return [r for r in r_list if r["target"] == target]


# ------------------------------------------------------------------ 1: benchmark at small p
counts = [c["ref"]["count"] for c in CASES]
put("OutMin", sci(min(counts)), "benchmark at small p: fewest outcomes of a full enumeration (21 cases)", True)
put("OutMax", sci(max(counts)), "benchmark at small p: most outcomes of a full enumeration", True)
put("OursErrMult", sci(max(r["err_ours"] for r in mult)), "multinomial tests (k = 3 to 6, p near 0.05, 1e-8, 1e-20): largest relative error of our tool", True)
put("OursErrTab", sci(max(r["err_ours"] for r in tabs)), "tables (2 x 4, 3 x 3, 3 x 4, same p): largest relative error of our tool", True)
put("FisherErr", sci(max(r["err_existing"] for r in tabs)), "the same tables: largest relative error of fisher.test", True)
put("EmErrFive", sci(max(r["err_existing"] for r in at(mult, 0.05))), "multinomial tests, p near 0.05: largest relative error of ExactMultinom", True)
e8 = [r["err_existing"] for r in at(mult, 1e-8)]
put("EmErrEightLo", sci(min(e8)), "multinomial tests, p near 1e-8: smallest relative error of ExactMultinom", True)
put("EmErrEightHi", sci(max(e8)), "multinomial tests, p near 1e-8: largest relative error of ExactMultinom", True)
absx = [abs(r["existing"]["p"] - float(r["p_exact"])) for r in mult]
put("EmAbsLo", sci(min(absx)), "multinomial tests, all 12 cases: smallest absolute error of ExactMultinom", True)
put("EmAbsHi", sci(max(absx)), "multinomial tests, all 12 cases: largest absolute error of ExactMultinom", True)
v20 = [r["existing"]["p"] for r in at(mult, 1e-20)]
put("EmTwentyNeg", sum(v < 0 for v in v20), f"multinomial tests, p near 1e-20: cases (of {len(v20)}) where ExactMultinom returns a negative value", False)
put("EmTwentyMin", sci(min(v20)), "the same: smallest value returned by ExactMultinom", True)
put("EmTwentyMax", sci(max(v20)), "the same: largest value returned by ExactMultinom (the exact p-values are 8e-21 to 7e-20)", True)
shapes = []
for r in rows:
    if (r["family"], r["shape"]) not in shapes:
        shapes.append((r["family"], r["shape"]))


def one(fam, shape, target):
    (r,) = [r for r in rows if r["family"] == fam and r["shape"] == shape and r["target"] == target]
    return r


grow_o = [one(f, s, 1e-20)["ours"]["t"] / one(f, s, 0.05)["ours"]["t"] for f, s in shapes]
grow_e = [one(f, s, 1e-20)["existing"]["t"] / one(f, s, 0.05)["existing"]["t"] for f, s in shapes]
put("OursGrowLo", f"{min(grow_o):.0f}", "time of our tool at p near 1e-20 / time at p near 0.05: smallest over the 7 shapes", False)
put("OursGrowHi", f"{max(grow_o):.0f}", "the same: largest", False)
put("ExGrowLo", f"{min(grow_e):.0f}", "time of the existing tool at p near 1e-20 / time at p near 0.05: smallest over the 7 shapes", False)
put("ExGrowHi", f"{max(grow_e):.0f}", "the same: largest", False)
put("LogGrow", f"{math.log(1e20) / math.log(1 / 0.05):.0f}", "log(1/p) at p = 1e-20 / log(1/p) at p = 0.05", False)
sp = [one(f, s, 1e-20)["existing"]["t"] / one(f, s, 1e-20)["ours"]["t"] for f, s in shapes]
put("SpeedLo", f"{min(sp):.0f}", "p near 1e-20: time of the existing tool / time of our tool, smallest over the 7 shapes", False)
put("SpeedHi", f"{max(sp):.0f}", "the same: largest", False)
loads = [load(s) for s in TIMING["uptime"]]
put("LoadLo", f"{min(loads):.0f}", "1-minute load average of the machine (16 cores) during the timing, smallest reading", False)
put("LoadHi", f"{max(loads):.0f}", "the same: largest reading", False)
fac = max(max(float(c["ref"]["p"]) / c["target"], c["target"] / float(c["ref"]["p"])) for c in CASES)
put("TargetFactor", f"{math.ceil(fac)}", "each p-value of the benchmark at small p is within this factor of its target", False)

# ------------------------------------------------------------------ 3: correctness sweep
put("SweepCases", SWEEP["counted"], "correctness sweep (k = 2 to 8; chisq, llr, prob): cases", False)
put("SweepErr", sci(SWEEP["max_rel_err"], 2), "correctness sweep: largest relative error of our multinomial test", True)
put("SweepMinP", sci(SWEEP["min_p"], 2), "correctness sweep: smallest p-value", True)
put("SweepBelow", SWEEP["cases_p_below_1e200"], "correctness sweep: cases with p below 1e-200", False)
put("SweepOutMax", sci(SWEEP["largest_outcomes"]), "correctness sweep: most outcomes of a full enumeration", True)
put("SweepTieCases", SWEEP["near_tie_cases_inside_tau"], "correctness sweep: cases with an outcome inside the tie tolerance (the reference uses the tie rule of the tool)", False)

# ------------------------------------------------------------------ 4: the two tools of the benchmark
fr = FC["frontier"]
for f, nm in (("gof", "Gof"), ("t2k", "Ttwo"), ("rxc", "Rxc")):
    put(f"{nm}DiffMax", sci(fr[f]["largest"]["diff"]), f"stored benchmark, {f}: largest |p_ours - p_existing|", True)
    put(f"{nm}Groups", len(fr[f]["groups_above_1e9"]), f"stored benchmark, {f}: (shape, n) with a difference above 1e-9 for some seed", False)
    put(f"{nm}Common", fr[f]["groups_common_factor"], f"stored benchmark, {f}: of these, the ones where the 3 seeds give the same relative error factor", False)
wide = [x for f in ("t2k", "rxc") for g in fr[f]["groups_above_1e9"] if not g["common_factor"] for x in g["r"]
        if abs(x) > 5e-8]
put("TabWideCases", len(wide), "stored benchmark, tables, (shape, n) with no common factor: cases with |p_existing - p_ours| / p_ours > 5e-8", False)
put("TabWideLarger", sum(x > 0 for x in wide), "of these, the cases where fisher.test gives the larger p-value", False)
put("TabWideMax", sci(max(wide)), "of these, the largest (p_existing - p_ours) / p_ours", True)
k3 = FC["exact_gof_k3"] + BIG
put("GofExactCases", len(k3), "gof, k = 3, n = 2^17, 2^18 (and 2^21 if computed): benchmark cases with an exact p-value", False)
put("GofExactOurs", sci(max(r["err_ours"] for r in k3)), "these cases: largest relative error of our tool", True)
put("GofExactEmLo", sci(min(r["err_existing"] for r in k3)), "these cases: smallest relative error of ExactMultinom", True)
put("GofExactEmHi", sci(max(r["err_existing"] for r in k3)), "these cases: largest relative error of ExactMultinom", True)
d17 = [(float(r["exact"]) - r["p_existing"]) / (1 - float(r["exact"])) for r in k3 if r["n"] == 2 ** 17]
put("GofDeltaSeventeen", sci(sum(d17) / len(d17), 2), "gof k = 3, n = 2^17: (p_exact - p_ExactMultinom) / (1 - p_exact), mean of the 3 seeds", True)
if BIG:
    b = BIG[0]
    put("GofBigErrOurs", sci(b["err_ours"]), "gof k = 3, n = 2^21, seed 2: relative error of our tool", True)
    put("GofBigErrEm", sci(b["err_existing"]), "the same: relative error of ExactMultinom", True)
ex = FC["exact_small"]
t23 = [r for r in ex if r["family"] == "t2k"]
put("TtwoSmallN", f"{t23[0]['n']:,}".replace(",", "\\,"), "the only small case family (2 x 3 tables) with a difference above 1e-9: N", False)
put("TtwoSmallErrOurs", sci(max(r["err_ours"] for r in t23)), "2 x 3 tables, N = 16384, seeds 0 to 2: largest relative error of our tool (full enumeration)", True)
put("TtwoSmallErrFisher", sci(min(r["err_existing"] for r in t23)), "the same: smallest relative error of fisher.test", True)
sm = FC["small"]
put("GofSmallMax", sci(sm["gof"]["largest"]["diff"]), "gof, small cases (k = 3 to 6, enumeration possible): largest difference of the two tools", True)
put("RxcSmallMax", sci(sm["rxc"]["largest"]["diff"]), "3 x 3 and 3 x 4 tables, small cases: largest difference of the two tools", True)

OUT.write_text("\n".join(LINES) + "\n")
print("\n".join(LINES))

# ------------------------------------------------------------------ table
NAME = {"gof": lambda s: f"$X^2$, $k = {s}$", "t2k": lambda s: f"Fisher, ${s[0]} \\times {s[1]}$",
        "rxc": lambda s: f"Fisher, ${s[0]} \\times {s[1]}$"}
T = [r"\begin{tabular}{@{}lrrrrrrrrr@{}}", r"\toprule",
     r" & & \multicolumn{4}{c}{$p$ near $10^{-8}$} & \multicolumn{4}{c}{$p$ near $10^{-20}$} \\",
     r"\cmidrule(lr){3-6}\cmidrule(l){7-10}",
     r" & & \multicolumn{2}{c}{Time (ms)} & \multicolumn{2}{c}{Relative error} & \multicolumn{2}{c}{Time (ms)} & \multicolumn{2}{c}{Relative error} \\",
     r"\cmidrule(lr){3-4}\cmidrule(lr){5-6}\cmidrule(lr){7-8}\cmidrule(l){9-10}",
     r"Test & $n$ & ours & existing & ours & existing & ours & existing & ours & existing \\", r"\midrule"]
prev = None
for f, s in shapes:
    if prev == "gof" and f != "gof":
        T.append(r"\midrule")
    prev = f
    cells = [NAME[f](s), f"{one(f, s, 1e-8)['n']:,}".replace(",", "\\,")]
    for target in (1e-8, 1e-20):
        r = one(f, s, target)
        cells += [cell_ms(r["ours"]["t"]), cell_ms(r["existing"]["t"]),
                  cell_err(r["err_ours"], r["ours"]["p"]), cell_err(r["err_existing"], r["existing"]["p"])]
    T.append(" & ".join(cells) + r" \\")
T += [r"\bottomrule", r"\end{tabular}"]
TAB.write_text("\n".join(T) + "\n")
print("\n".join(T))
