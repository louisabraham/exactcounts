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

# ------------------------------------------------------------ sentences of the paper (built from the numbers above)
VAL = dict(x[len("\\newcommand{\\Mr"):].split("} % ")[0].split("}{", 1) for x in LINES)
header = (REPO / "core" / "exactcounts" / "ranks.hpp").read_text()
for c in ("kNsPerDp = 0.18, kNsPerStep = 30, kNsPerStepMax = 150;", "lam = 12.5,", "0.5 * d::kNsPerStep * d::mitm_steps(cs, n1) <= 4 * tdp",
          "1e5 + tdp / d::kNsPerStepMax"):
    assert c in header, f"the cost model of ranks.hpp has changed: {c}"
big = [v for k, v in S["merge"].items() if "|unequal|chisq|" in k and int(k.split("|")[4]) >= 192]
VAL.update(ULo=f"{min(v['merge'] for v in big):.2f}", UHi=f"{max(v['merge'] for v in big):.2f}")
TEXT = {
    "TailText": r"""A new sum is rare, but it is long: its number of terms is of order $\sqrt n$. For $k = 3$, the updates cost about $4$ terms per row for every $n$, and a new sum is made for @TailThreeSumsPctNfour@ rows in $100$ at $n = 10^4$ and for @TailThreeSumsPctNseven@ rows in $100$ at $n = 10^7$. These few sums hold $@TailThreeSharePctNfour@\,\%$ of all the terms at $n = 10^4$, and $@TailThreeSharePctNseven@\,\%$ at $n = 10^7$. So in practice the time of the tail pass grows faster than the number of rows: for $n \ge 10^4$, as $n^{@TailThreeExpUpdate@}$ for $k = 3$ and $n^{@TailFourExpUpdate@}$ for $k = 4$, against $n^{@TailThreeExpFirst@}$ and $n^{@TailFourExpFirst@}$ for the first pass, and $n^{@TailThreeExpDirect@}$ and $n^{@TailFourExpDirect@}$ when each tail is summed again. For $k = 3$, the tail pass takes $@TailThreeRatioUpdateNfour@$ times the time of the first pass at $n = 10^4$, and $@TailThreeRatioUpdateNseven@$ times at $n = 10^7$.""",
    "MergeText": r"""for $2 \times 6$, $3 \times 4$, $4 \times 4$ and $3 \times 6$ tables with unequal totals and $N \ge 192$, the lists have $@ULo@$ to $@UHi@$ pairs before the merge for one pair after it.""",
    "MergeEqualText": r"""Tables with equal row totals and equal column totals are different: all the expected counts are equal, so $X^2$ is a constant times a sum of squares of integers, minus a constant, and it takes few values. There, the merge is important: it puts $@GrowFourFourMerge@$ pairs into one for a $4 \times 4$ table with $N = @GrowFourFourN@$, and $@GrowThreeSixMerge@$ for a $3 \times 6$ table with $N = @GrowThreeSixN@$ ($p$ near $10^{-3}$).""",
    "DropText": r"""The drop acts only when $N$ is large enough: up to $N = 200$, at least $@KeptPctLoNtwohundred@\,\%$ of the states are kept. For $k = 10$ and $k = 30$ levels and $N$ from $200$ to $1000$, the number of operations grows as $N^{@DpExpNodropMidLo@}$ to $N^{@DpExpNodropMidHi@}$ with no drop and as $N^{@DpExpDropMidHi@}$ with the drop; for larger $N$, with the drop, it grows as $N^{@DpExpDropHighLo@}$ to $N^{@DpExpDropHighHi@}$. At $N = 1000$, the drop divides the number of operations by $@DropGainLoNthousand@$ to $@DropGainHiNthousand@$.""",
    "JoinText": r"""for $k = 10$ and $k = 30$ levels and $N \ge 200$, it divides the number of operations by $@JoinWorkLo@$ to $@JoinWorkHi@$ and the time by $@JoinTimeLo@$ to $@JoinTimeHi@$.""",
    "CostModelText": r"""Both costs are estimated before any run, in $O(k^2)$ operations. Let $q = n_1/N$.
\emph{Dynamic programming.} The estimate uses a normal model of the states. After levels with $C$ observations in total, the variance of $j$ is $\sigma_J^2 = n_1\frac CN\bigl(1 - \frac CN\bigr)\frac{N - n_1}{N - 1}$. Given the mean value $j = qC$, the variance of $2s$ is $\sigma_S^2 = \frac{qC(C - qC)}{C - 1}V$, where $V$ is the variance of the doubled mid-ranks of these $C$ observations. The number of kept states is estimated by the area of an ellipse, $A(C) = \pi(\lambda\sigma_J + 1)(\lambda\sigma_S + 1)$ with $\lambda = 12.5$. A step that adds a level of $c_i$ observations costs $A(C)\min(c_i + 1,\ 2\lambda\sigma_x + 1) + A(C + c_i)$, where $\sigma_x^2 = (n_1 - qC)\frac{c_i}{N - C}\bigl(1 - \frac{c_i}{N - C}\bigr)$. The cost $D$ is the sum over the steps of the two passes, for the join level $c^\star$ that makes it smallest; the two passes then use this level. The estimated time is $0.18\,D$~ns.
\emph{Listing.} The levels are sorted by decreasing total; the first $\lceil k/2\rceil$ levels are one group, the others are the second group. With $\sigma_i^2 = q(1 - q)\frac{c_i(N - c_i)}{N - 1}$, the outcomes of probability at least $e^{-L}$ are counted, in a normal model, as the points of a ball of radius $r$, where $r^2 = 2\bigl(L - \frac{k - 1}2\log(2\pi) - \sum_{i < k}\log\sigma_i\bigr)$, or $1$ if this is less than $1$. The estimated number of steps is $M = \sum_G v_{|G|}\,r^{|G|}\prod_{i \in G}\sigma_i$ over the two groups $G$, with $v_m$ the volume of the unit ball of dimension $m$.
\emph{Choice.} $M$ is too large by a factor of $2$ or more in most cases, so we try the listing when half of its estimated time, at $30$~ns per step, is at most $4$ times that of the dynamic programming: $M \le 0.048\,D$. The listing counts its steps, and it stops after $10^5 + 0.18\,D/150$ steps. With at most $150$~ns per step, a stopped listing then costs at most the estimated time of the dynamic programming plus $15$~ms, and the dynamic programming starts from zero. The constants are fixed; we measured $@NsDpLo@$ to $@NsDpHi@$~ns per unit of $D$ and $@NsStepLo@$ to $@NsStepHi@$~ns per step of the listing.""",
}
for name, t in TEXT.items():
    for v in set(t.split("@")[1::2]):
        t = t.replace(f"@{v}@", str(VAL[v]))
    LINES.append(f"\\providecommand{{\\Mr{name}}}{{{t}}}")

OUT.write_text("% written by paper/scripts/review4_numbers.py\n" + "\n".join(LINES) + "\n")
print(f"{OUT.relative_to(REPO)}: {len(LINES)} macros")
