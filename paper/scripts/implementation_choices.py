#!/usr/bin/env python3
"""Numbers of the measurements of benchmarks/implementation_choices (tails, merging of partial tables, rank test).

Reads benchmarks/implementation_choices/results/summary.json (written by analyze.py there);
writes generated/numbers_implementation_choices.tex (macros \\Mr...: numbers, and the sentences \\Mr...Text that use them).
"""
import json
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
S = json.load(open(REPO / "benchmarks" / "implementation_choices" / "results" / "summary.json"))
OUT = REPO / "paper" / "generated" / "numbers_implementation_choices.tex"
LINES = []


def put(name, value, what):
    assert name.isalpha(), name
    LINES.append(f"\\newcommand{{\\Mr{name}}}{{{value}}} % {what}")


def sci(x):
    e = len(str(int(x))) - 1
    return f"{x / 10**e:.0f} \\times 10^{{{e}}}"


# ------------------------------------------------------------ 1: tails, one pass
for key, nm, what, top in (("mn3", "Three", "k = 3", (10**7, "Nseven")), ("mn4", "Four", "k = 4", (10**6, "Nsix")),
                           ("t23", "Tab", "2 x 3 tables", (10**7, "Nseven"))):
    t = S["tails"][key]
    for q, n2, w in (("time_update", "ExpUpdate", "time with the updates"), ("time_direct", "ExpDirect", "time with a new sum of each tail"),
                     ("terms_update", "ExpTerms", "terms with the updates"), ("rows", "ExpRows", "rows")):
        put(f"Tail{nm}{n2}", f"{t['exponents'][q]['median']:.2f}", f"{what}: exponent of n, {w} (p near 1e-8, n >= 1e4)")
    for n, n2 in ((10**4, "Nfour"), top):
        put(f"Tail{nm}StepsPerRow{n2}", f"{t['by_n'][str(n)]['steps_per_row']:.1f}", f"{what}, n = {n:.0e}: update steps per row (median)")
    put(f"Tail{nm}ErrSumsPerK", f"{t['sums_per_1000_rows']['error']:.2f}", f"{what}: new sums for the bound of the rounding error, per 1000 rows")
    terms = sum(t["terms"].values())
    put(f"Tail{nm}ErrTermsPct", f"{100 * t['terms']['error'] / terms:.0f}", f"{what}: percent of the terms in these new sums")
    pf = t["p_factor"]
    for q, n2, w in (("rows", "Rows", "rows"), ("chi2", "Chi", "chi-square quantiles to the power (k-2)/2"),
                     ("time", "Time", "time")):
        put(f"Tail{nm}{n2}Factor", f"{pf[q]['median']:.1f}", f"{what}: p near 1e-8 against p near 0.5, ratio of the {w} (median over n)")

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
    put(f"Grow{nm}Tables", f"{g[-1]['per']:,.0f}".replace(",", "\\,"), "the same: partial tables per entry at this N")
mx = max(S["merge_big"][f"{sh}|unequal|chisq|0.001"]["per"] for sh in WORD)
put("TablesUnequalChisqMax", f"{mx:.2f}", "unequal margins, chisq, p near 1e-3: largest number of partial tables per entry, the four shapes")

# ------------------------------------------------------------ 3: rank test
R = S["ranks"]
for nm, N in (("Ntwohundred", 200), ("Nthousand", 1000)):
    g = [d["gain"] for d in R["gain"] if d["N"] == N]
    put(f"DropGainLo{nm}", f"{min(g):.1f}", f"Mann-Whitney, N = {N}: operations with no drop / with the drop, smallest")
    put(f"DropGainHi{nm}", f"{max(g):.1f}", "the same, largest")
for lo, nm, w in ((200, "Mid", "N from 200 to 1000"), (1000, "High", "N from 1000 to 3000")):
    for dr, n2 in (("True", "Drop"), ("False", "Nodrop")):
        e = [v["work"] for k, v in R["exponents"].items() if k.endswith(f"{dr}|{lo}")]
        if e:
            put(f"DpExp{n2}{nm}Lo", f"{min(e):.1f}", f"Mann-Whitney, {w}: exponent of N of the operations, {n2.lower()}, smallest")
            put(f"DpExp{n2}{nm}Hi", f"{max(e):.1f}", "the same, largest")
ch = {d["K"]: d for d in R["choice"]}
assert min(ch.values(), key=lambda d: d["mean"])["K"] == 6, "another limit of the number of levels is better"
header = (REPO / "core" / "exactcounts" / "ranks.hpp").read_text()
assert "kMaxListLevels = 6;" in header, "the limit of the number of levels has changed"
put("ChoiceTables", ch[6]["tables"], "Mann-Whitney: tables used to choose the number of levels")
put("ChoiceMeanSix", f"{ch[6]['mean']:.2f}", "limit of 6 levels: time / time of the better method, geometric mean")
put("ChoiceWorstSix", f"{ch[6]['worst']:.1f}", "the same, largest")
put("ChoiceWorstSixUs", f"{1e6 * ch[6]['worst_t']:.0f}", "time of this case, microseconds")

# the listing of the most probable outcomes (Section 4.3), against IsoSpec and the greedy listing
iso = json.loads((REPO / "benchmarks/most_probable_outcomes/results.json").read_text())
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

OUT.write_text("% written by paper/scripts/implementation_choices.py\n" + "\n".join(LINES) + "\n")
print(f"{OUT.relative_to(REPO)}: {len(LINES)} macros")
