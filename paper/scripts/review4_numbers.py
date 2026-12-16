#!/usr/bin/env python3
"""Numbers of the measurements of experiments/bench/review4 (tail pass, merging of partial tables, rank test).

Reads experiments/bench/review4/results/summary.json (written by analyze.py there);
writes generated/numbers_review4.tex (macros \\Mr...: numbers, and the sentences \\Mr...Text that use them).
"""
import json
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
S = json.load(open(REPO / "experiments" / "bench" / "review4" / "results" / "summary.json"))
OUT = REPO / "paper" / "generated" / "numbers_review4.tex"
LINES = []


def put(name, value, what):
    assert name.isalpha(), name
    LINES.append(f"\\newcommand{{\\Mr{name}}}{{{value}}} % {what}")


def sci(x):
    e = len(str(int(x))) - 1
    return f"{x / 10**e:.0f} \\times 10^{{{e}}}"


# ------------------------------------------------------------ 1: tail pass
for key, nm, what, top in (("mn3", "Three", "k = 3", (10**7, "Nseven")), ("mn4", "Four", "k = 4", (10**6, "Nsix")),
                           ("t23", "Tab", "2 x 3 tables", (10**7, "Nseven"))):
    t = S["tails"][key]
    for q, n2, w in (("t_first", "First", "time of the first pass"), ("t_update", "Update", "time of the tail pass, updates"),
                     ("t_direct", "Direct", "time of the tail pass, direct sums"),
                     ("set-up + first + update (whole call)", "Whole", "time of the whole call, updates"),
                     ("walk", "Rows", "rows and loop nodes"), ("steps", "Steps", "update steps"),
                     ("steps + new terms", "Terms", "all terms, updates and new sums"),
                     ("no error limit: steps + terms", "Free", "all terms with no limit on the rounding error")):
        if q in t["exponents"]:
            put(f"Tail{nm}Exp{n2}", f"{t['exponents'][q]['median']:.2f}", f"{what}: exponent of n, {w} (n >= 1e4)")
    for n, n2 in ((10**4, "Nfour"), top):
        r = t["by_n"][str(n)]
        for q, n3, f, w in (("update", "RatioUpdate", "{:.1f}", "tail pass with updates / first pass"),
                            ("direct", "RatioDirect", "{:.0f}", "tail pass with direct sums / first pass"),
                            ("gain", "Gain", "{:.0f}", "time, direct sums / updates"),
                            ("steps", "StepsPerRow", "{:.1f}", "update steps per row"),
                            ("between", "StepsPerSum", "{:.0f}", "update steps per new sum"),
                            ("per_sum", "TermsPerSum", "{:.0f}", "terms per new sum"),
                            ("over", "Overhead", "{:.1f}", "time with / without the limit on the rounding error")):
            if r[q] is not None:
                put(f"Tail{nm}{n3}{n2}", f.format(r[q]), f"{what}, n = {n:.0e}: {w} (median)")
        put(f"Tail{nm}SumsPct{n2}", f"{100 * r['sums']:.1f}", f"{what}, n = {n:.0e}: new sums per 100 rows (median)")
        put(f"Tail{nm}SharePct{n2}", f"{100 * r['share']:.0f}", f"{what}, n = {n:.0e}: percent of the terms from new sums (median)")
    d = sorted(x for x in t["double_time"] if x)
    if len(d) == len(t["double_time"]):
        put(f"Tail{nm}DoubleN", sci(d[len(d) // 2]), f"{what}: n where the new sums take half of the time (median of the series)")

# ------------------------------------------------------------ 2: merging
WORD = {"2|6": "TwoSix", "3|4": "ThreeFour", "4|4": "FourFour", "3|6": "ThreeSix"}
for sh, nm in WORD.items():
    for mg, n2 in (("unequal", "Unequal"), ("rows", "Rows"), ("equal", "Equal")):
        for stat, n3 in (("chisq", "Chisq"), ("prob", "Prob")):
            m = S["merge_big"][f"{sh}|{mg}|{stat}|0.001"]
            w = f"{sh.replace('|', ' x ')}, {mg} margins, {stat}, N = {m['N']}, p near 1e-3"
            put(f"Merge{nm}{n2}{n3}", f"{m['merge']:.2f}" if m["merge"] < 10 else f"{m['merge']:.0f}", f"{w}: pairs / entries")
            put(f"Tables{nm}{n2}{n3}", f"{m['per']:.2f}" if m["per"] < 10 else f"{m['per']:.0f}", f"{w}: partial tables per entry")
    g = S["growth"][f"{sh}|0.001"]
    put(f"Grow{nm}N", g[-1]["N"], f"{sh.replace('|', ' x ')}, equal margins, X^2, p near 1e-3: largest N")
    put(f"Grow{nm}Merge", f"{g[-1]['merge']:.0f}", "the same: pairs / entries at this N")

# ------------------------------------------------------------ 3: rank test
R = {k: v for k, v in S["ranks"].items()}
drop = [d for k, v in R.items() if k.endswith("True") for d in v if d["N"] >= 200]
put("JoinWorkLo", f"{min(d['one'] / d['two'] for d in drop):.1f}", "rank test, N >= 200: work of one pass / two passes joined, smallest")
put("JoinWorkHi", f"{max(d['one'] / d['two'] for d in drop):.1f}", "the same, largest")
tm = [d["t_one"] / d["t_two"] for d in drop if d["t_two"]]
put("JoinTimeLo", f"{min(tm):.1f}", "rank test, N >= 200: time of one pass / two passes joined, smallest")
put("JoinTimeHi", f"{max(tm):.1f}", "the same, largest")
for N, nm in ((200, "Ntwohundred"), (1000, "Nthousand")):
    kept, gain = [], []
    for k, v in R.items():
        if k.endswith("False"):
            a = {d["N"]: d for d in v}[N]
            b = {d["N"]: d for d in R[k.replace("False", "True")]}[N]
            kept.append(100 * b["states"] / a["states"])
            gain.append(a["two"] / b["two"])
    put(f"KeptPctLo{nm}", f"{min(kept):.0f}", f"rank test, N = {N}: percent of the states kept by the drop, smallest")
    put(f"KeptPctHi{nm}", f"{max(kept):.0f}", "the same, largest")
    put(f"DropGainLo{nm}", f"{min(gain):.1f}", f"rank test, N = {N}: work with no drop / with the drop, smallest")
    put(f"DropGainHi{nm}", f"{max(gain):.1f}", "the same, largest")
for lo, nm, w in ((200, "Mid", "N from 200 to 1000"), (1000, "High", "N from 1000 to 2000 or 3000")):
    for dr, n2 in (("True", "Drop"), ("False", "Nodrop")):
        e = [v["two"] for k, v in S["ranks_exp"].items() if k.endswith(f"{dr}|{lo}")]
        if e:
            put(f"DpExp{n2}{nm}Lo", f"{min(e):.1f}", f"rank test, {w}: exponent of N of the work, {n2.lower()}, smallest")
            put(f"DpExp{n2}{nm}Hi", f"{max(e):.1f}", "the same, largest")
m = [d for d in S["model"] if d["k"] >= 5 and d["N"] >= 100]
ns = [1e9 * d["t_dp"] / d["dp_cost"] for d in m]
st = [1e9 * d["t_list"] / d["steps"] for d in S["model"] if d["steps"] >= 1000]
put("NsDpLo", f"{min(ns):.2f}", "measured ns per unit of dp_cost (k >= 5, N >= 100), smallest")
put("NsDpHi", f"{max(ns):.2f}", "the same, largest")
put("NsStepLo", f"{min(st):.0f}", "measured ns per listing step (at least 1000 steps), smallest")
put("NsStepHi", f"{max(st):.0f}", "the same, largest")

# the listing of the most probable outcomes (Section 4.3), against IsoSpec and the greedy listing
iso = json.loads((REPO / "experiments/bench/isospec/results.json").read_text())
put("IsoVersion", iso["isospec_version"], "version of IsoSpecPy")
for d in iso["cases"]:
    nm, w = d["name"], f"k = {len(d['weights'])}, n = {d['n']}, eps = {d['eps']:g}"
    for tool in ("ours", "isospec", "greedy"):
        put(f"List{tool.capitalize()}Ns{nm}", f"{d[tool + '_ns']:,.0f}".replace(",", r"\,"), f"{w}: ns per outcome, {tool}")
        if not nm.startswith("Five"):
            continue
        put(f"List{tool.capitalize()}Size{nm}", f"{d[tool + '_outcomes'] / 1e6:.1f}", f"{w}: millions of outcomes, {tool}")
        t = d[tool + "_ns"] * d[tool + "_outcomes"] / 1e9
        put(f"List{tool.capitalize()}Time{nm}", f"{t:.2g}", f"{w}: seconds, {tool}")
gain = [d["isospec_ns"] / d["ours_ns"] for d in iso["cases"]]
put("ListGainLo", f"{min(gain):.1f}", "time per outcome of IsoSpec / ours, smallest")
put("ListGainHi", f"{max(gain):.1f}", "the same, largest")

# two-sample Cramer-von Mises: the statistic on mid-ranks against W^2 (Section 1.2)
mid = json.loads((REPO / "experiments/bench/cvm_midrank/results.json").read_text())
put("MidrankTables", f"{mid['tables']:,}".replace(",", r"\,"), "random small tables")
put("MidrankEqual", mid["equal"], "with the same exact p-value for the two statistics")

# the constants of the cost model that the paper gives (Section 3.5, Appendix B)
header = (REPO / "core" / "exactcounts" / "ranks.hpp").read_text()
for c in ("kNsPerDp = 0.18, kNsPerStep = 30, kNsPerStepMax = 150;", "lam = 12.5,", "0.5 * d::kNsPerStep * d::mitm_steps(cs, n1) <= 4 * tdp",
          "1e5 + tdp / d::kNsPerStepMax"):
    assert c in header, f"the cost model of ranks.hpp has changed: {c}"

OUT.write_text("% written by paper/scripts/review4_numbers.py\n" + "\n".join(LINES) + "\n")
print(f"{OUT.relative_to(REPO)}: {len(LINES)} macros")
