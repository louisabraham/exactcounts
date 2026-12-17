#!/usr/bin/env python3
"""Certified bounds of the p-value of r x c tables: coverage, width against time, decisions at alpha = 0.05.

Reads experiments/bench/table_bounds/results/{cover,width,decide}.jsonl and meta.json (written by run.py there);
writes generated/numbers_tbounds.tex (macros \\Tb...; the comment of each line says if it is for math mode) and
figures/fig_tbounds.pdf (three panels: coverage, width against time, decisions).
"""
import json
import math
from collections import defaultdict
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
RES = REPO / "experiments" / "bench" / "table_bounds" / "results"
OUT = REPO / "paper" / "generated" / "numbers_tbounds.tex"
FIG = REPO / "paper" / "figures" / "fig_tbounds.pdf"
LINES = ["% written by paper/scripts/table_bounds_eval.py"]
ALPHA = 0.05

INK, INK2, MUTED, GRID = "#1d1d1b", "#52514e", "#898781", "#e4e4e0"
OURS, EXIST = "#2a78d6", "#eb6834"
plt.rcParams.update({"font.family": "serif", "font.size": 8, "axes.edgecolor": "#c3c2b7",
                     "axes.linewidth": 0.6, "xtick.color": INK2, "ytick.color": INK2,
                     "axes.labelcolor": INK, "legend.fontsize": 7, "xtick.labelsize": 7,
                     "ytick.labelsize": 7, "axes.spines.top": False, "axes.spines.right": False,
                     "pdf.fonttype": 42})


def put(name, value, what):
    assert name.isalpha(), name
    LINES.append(f"\\newcommand{{\\Tb{name}}}{{{value}}} % {what}")


def read(name):
    return [json.loads(line) for line in open(RES / name) if line.strip()]


def sci(x, digits=0):
    """x for math mode: 10^{e} or a \\times 10^{e}."""
    e = math.floor(math.log10(x))
    m = x / 10 ** e
    if round(m, digits) >= 10:
        m, e = m / 10, e + 1
    if round(m, digits) == 1:
        return f"10^{{{e}}}"
    return f"{m:.{digits}f} \\times 10^{{{e}}}"


def intnum(n):
    """An integer for math mode, with a thin space every three digits."""
    return f"{n:,}".replace(",", "\\,")


def pct(x):
    """A share in percent, for text mode (no % sign)."""
    return f"{100 * x:.0f}"


def secs(x):
    """A time in seconds, for text mode."""
    if x < 0.01:
        return f"{x * 1000:.1f}\\,ms" if x < 0.001 else f"{x * 1000:.0f}\\,ms"
    return f"{x:.2f}\\,s" if x < 1 else f"{x:.1f}\\,s"


def width(lo, hi):
    """(p_upper - p_lower) / p_upper."""
    return (hi - lo) / hi if hi > 0 else 1.0


# ------------------------------------------------------------------ 1. coverage
cover = [d for d in read("cover.jsonl") if "skipped" not in d]
cases = {}
for d in cover:  # one case per (table, statistic): two targets can give the same table
    cases[(json.dumps(d["table"]), d["stat"])] = d
cases = list(cases.values())
shapes = sorted({tuple(d["shape"]) for d in cases})
p = np.array([d["enum"]["p"] for d in cases])
assert all(d["enum"]["near"] == 0 for d in cases), "a table near the threshold: compare with p_in and p_out"
viol = defaultdict(int)
for d in cases:
    q = d["enum"]["p"]
    for name, run, part in (("Young", "lib", "young"), ("Fourier", "lib", "fourier"), ("Stress", "stress", "fourier")):
        b = d[run][part]
        viol[name] += (b["lo"] > q) + (b["hi"] < q)
lib_rel = max(abs(d["lib_p"] - d["enum"]["p"]) / d["enum"]["p"] for d in cases)
ran = [d for d in cases if d["lib"]["plan"]["ok"]]
wf = np.array([(d["lib"]["fourier"]["hi"] - d["lib"]["fourier"]["lo"]) / d["enum"]["p"] for d in ran])
pf = np.array([d["enum"]["p"] for d in ran])
ry = np.array([d["lib"]["young"]["hi"] / d["enum"]["p"] for d in cases])
hi_p, mid_p = pf >= 1e-3, (pf >= 1e-5) & (pf < 1e-3)

put("CovCases", intnum(len(cases)), "coverage: number of cases (a table and a statistic), math mode")
put("CovSets", intnum(len({(json.dumps(d['R']), json.dumps(d['C'])) for d in cases})),
    "coverage: number of sets of totals, math mode")
put("CovShapes", ", ".join(f"${r} \\times {c}$" for r, c in shapes), "coverage: the shapes of the tables, text mode")
put("CovNMin", intnum(min(d["N"] for d in cases)), "coverage: smallest N, math mode")
put("CovNMax", intnum(max(d["N"] for d in cases)), "coverage: largest N, math mode")
put("CovTablesMin", intnum(min(d["ntables"] for d in cases)), "coverage: fewest tables with the totals, math mode")
put("CovTablesMax", intnum(max(d["ntables"] for d in cases)), "coverage: most tables with the totals, math mode")
put("CovPMin", sci(p.min()), "coverage: smallest p of the cases, math mode")
put("CovPMax", f"{p.max():.2f}", "coverage: largest p of the cases, math mode")
put("CovViolations", intnum(viol["Young"] + viol["Fourier"] + viol["Stress"]),
    "coverage: number of bounds on the wrong side of p (all the bounds), math mode")
put("CovLibAgree", sci(lib_rel), "coverage: largest relative difference of the p of the enumeration and the exact p of "
    "the library, math mode")
put("CovFourierCases", intnum(len(ran)), "coverage: cases where the Fourier method runs (Young's p_upper >= 1e-5), math mode")
put("CovFourierMedWidth", f"{100 * np.median(wf[hi_p]):.1f}", "coverage, p >= 1e-3: median of (p_upper - p_lower) / p "
    "of the Fourier method, in percent, text mode")
put("CovFourierHighShare", pct(np.mean(wf[hi_p] <= 0.05)), "coverage, p >= 1e-3: share of the cases with width <= 5% "
    "of p (Fourier), in percent, text mode")
put("CovFourierMaxWidth", f"{wf[hi_p].max():.1f}", "coverage, p >= 1e-3: largest (p_upper - p_lower) / p of the "
    "Fourier method, math mode")
put("CovFourierMidMedWidth", f"{100 * np.median(wf[mid_p]):.0f}", "coverage, 1e-5 <= p < 1e-3: median of "
    "(p_upper - p_lower) / p of the Fourier method, in percent, text mode")
put("CovYoungMedRatio", f"{np.median(ry[p < 1e-3]):.0f}", "coverage, p < 1e-3: median of p_upper / p of Young's bound, "
    "math mode")
put("CovYoungMinRatio", f"{ry[p < 1e-3].min():.0f}", "coverage, p < 1e-3: smallest p_upper / p of Young's bound, math mode")
put("CovYoungMaxRatio", sci(ry[p < 1e-3].max()), "coverage, p < 1e-3: largest p_upper / p of Young's bound, math mode")

# ------------------------------------------------------------------ 2. width against time
width_runs = [d for d in read("width.jsonl") if not d["key"].endswith("|table") and "error" not in d]
wcase = defaultdict(dict)
for d in width_runs:
    wcase[(tuple(d["shape"]), d["N"], d["stat"])][d["budget"]] = d


def fw(d):
    """Relative width of the Fourier interval of a run (1 when the method gives nothing)."""
    return width(d["fourier"]["lo"], d["fourier"]["hi"])


too_large = sorted({(k[0], k[1]) for k, v in wcase.items() if any(r["plan"]["too_large"] for r in v.values())})
fits = sorted({(k[0], k[1]) for k, v in wcase.items() if not any(r["plan"]["too_large"] for r in v.values())})
put("WidthCases", ", ".join(f"${r} \\times {c}$, $N = {intnum(n)}$" for (r, c), n in fits),
    "width: the shapes and N where the lattice fits, text mode")
put("WidthBudgetMin", f"{min(min(v) for v in wcase.values()):g}", "width: smallest budget (s), math mode")
put("WidthBudgetMax", f"{max(max(v) for v in wcase.values()):g}", "width: largest budget (s), math mode")
for b, nm in ((1, "One"), (10, "Ten")):
    ws = [fw(v[b]) for k, v in wcase.items() if b in v and (k[0], k[1]) in fits]
    put(f"WidthMed{nm}", f"{100 * np.median(ws):.1f}", f"width: median of (p_upper - p_lower) / p_upper of the Fourier "
        f"method at {b} s, over the cases where the lattice fits, in percent, text mode")
    put(f"WidthTwoPct{nm}", f"{sum(w <= 0.02 for w in ws)}/{len(ws)}", f"width: cases with width <= 2% at {b} s, "
        f"over the cases where the lattice fits (count/total), text mode")
# the smaller N of each shape: the width at 10 s (the larger of the two statistics)
WORD = {3: "Three", 4: "Four", 5: "Five", 6: "Six", 8: "Eight"}
for shape in sorted({k[0] for k in wcase}):
    ns = sorted({k[1] for k in wcase if k[0] == shape and (k[0], k[1]) in fits})
    if not ns:
        continue
    nm = f"{WORD[shape[0]]}By{WORD[shape[1]]}"
    w10 = max(fw(wcase[(shape, ns[0], st)][10]) for st in ("chisq", "prob") if 10 in wcase.get((shape, ns[0], st), {}))
    put(f"WidthN{nm}", intnum(ns[0]), f"width: the smaller N of the {shape[0]} x {shape[1]} tables, math mode")
    put(f"WidthTen{nm}", f"{100 * w10:.1f}" if w10 < 0.1 else f"{100 * w10:.0f}",
        f"width: {shape[0]} x {shape[1]}, smaller N: (p_upper - p_lower) / p_upper of the Fourier method at 10 s, "
        f"the larger of the two statistics, in percent, text mode")
nbig = max(r["plan"]["n"] for v in wcase.values() for r in v.values())
put("WidthLatticeMax", f"2^{{{int(round(math.log2(nbig)))}}}", "width: largest lattice used (points), math mode")
put("WidthLatticeMaxMB", f"{nbig * 32 / 2 ** 20:.0f}", "width: memory of the largest lattice used (MB, 32 bytes a point), "
    "text mode")
if too_large:
    put("WidthTooLarge", ", ".join(f"${r} \\times {c}$, $N = {intnum(n)}$" for (r, c), n in too_large),
        "width: cases where the lattice is larger than 2^25 points (only Young's bound), text mode")
    need = {k: max(r["plan"]["n_no_limit"] for r in v.values()) for k, v in wcase.items() if (k[0], k[1]) in too_large}
    put("WidthTooLargeNeed", ", ".join(f"2^{{{int(round(math.log2(need[k])))}}}" for k in sorted(need) if k[2] == "chisq"),
        "width: the smallest lattice of these cases (points), X^2, in the order of WidthTooLarge, math mode")
# the prob statistic where the period of the Fourier method fails (mass outside the period >= 1)
fail_w = sorted({(k[0], k[1], k[2]) for k, v in wcase.items()
                 if any(r["trace"] and r["trace"][-1][5] >= 1 for r in v.values())})
put("WidthPeriodFail", intnum(len(fail_w)), "width: cases where the bound of the mass outside the period is >= 1 "
    "(the Fourier method gives [0, 1]), math mode")

# ------------------------------------------------------------------ 3. decisions
dec = {}
for d in read("decide.jsonl"):  # one record per (table, statistic): two targets can give the same table
    if "skipped" not in d:
        dec.setdefault((json.dumps(d["table"]), d["stat"]), d)
dec = list(dec.values())
skipped = [d for d in read("decide.jsonl") if "skipped" in d]
BANDS = ["near", "0.001", "1e-06", "1e-12"]
BAND_LABEL = {"near": r"$0.01$ to $0.2$", "0.001": r"about $10^{-3}$", "1e-06": r"about $10^{-6}$",
              "1e-12": r"about $10^{-12}$"}


def settles(lo, hi):
    return hi < ALPHA or lo > ALPHA


def comb(r):
    return max(r["young"]["lo"], r["fourier"]["lo"]), min(r["young"]["hi"], r["fourier"]["hi"])


def ref_p(d):
    """p of reference and its source: the exact search; else the Fourier interval of 10 s if its width is <= 20%
    (geometric middle); else the asymptotic p (chi-square law), moved into the certified interval of the 10-s run
    (Young's bound and the Fourier method)."""
    ex = d.get("exact")
    if ex and ex.get("exact"):
        return ex["p"], "exact"
    lo, hi = comb(d["runs"]["10"])
    if hi > 0 and (hi - lo) <= 0.2 * hi:
        return math.sqrt(max(lo, 1e-300) * hi), "fourier"
    return min(max(d["asym_p"], lo), hi), "asymptotic"


def band_of(d):
    """The band of the p of reference (the target of the asymptotic p only chose the table): near: 0.01 to 0.2;
    0.001: 10^-4.5 to 0.01; 1e-06: 10^-9 to 10^-4.5; 1e-12: below 10^-9; above: above 0.2."""
    q = ref_p(d)[0]
    if q > 0.2:
        return "above"
    if q >= 0.01:
        return "near"
    if q >= 10 ** -4.5:
        return "0.001"
    return "1e-06" if q >= 1e-9 else "1e-12"


for d in dec:
    d["band"] = band_of(d)
rows = {}
for band in BANDS + ["near|medium", "near|large"]:
    b0, _, size = band.partition("|")
    ds = [d for d in dec if d["band"] == b0 and (not size or d["size"] == size)]
    y = [settles(d["young"]["young"]["lo"], d["young"]["young"]["hi"]) for d in ds]
    one = [settles(*comb(d["runs"]["1"])) for d in ds]
    ten = [settles(*comb(d["runs"]["10"])) for d in ds]
    refs = [ref_p(d) for d in ds]
    rows[band] = dict(n=len(ds), young=np.mean(y), one=np.mean(one), ten=np.mean(ten),
                      pmin=min(r[0] for r in refs), pmax=max(r[0] for r in refs),
                      src={s: sum(r[1] == s for r in refs) for s in ("exact", "fourier", "asymptotic")})
# exact p against the bounds of the medium tables (a check of the bounds beyond full enumeration)
exact_viol, exact_n = 0, 0
for d in dec:
    ex = d.get("exact")
    if ex and ex.get("exact"):
        exact_n += 1
        for r in [d["young"]] + list(d["runs"].values()):
            lo, hi = comb(r)
            exact_viol += (lo > ex["p"] * (1 + 1e-9)) + (hi < ex["p"] * (1 - 1e-9))
ty = np.array([d["young"]["young"]["seconds"] for d in dec])
near = [d for d in dec if d["band"] == "near"]
fail_d = [d for d in dec if any(r["trace"] and r["trace"][-1][5] >= 1 for r in d["runs"].values())]
nolat = [d for d in dec if d["runs"]["10"]["plan"]["too_large"]]

put("DecTables", intnum(len(dec)), "decisions: number of tables (each with one statistic), math mode")
put("DecShapes", ", ".join(f"${r} \\times {c}$" for r, c in sorted({tuple(d['shape']) for d in dec})),
    "decisions: the shapes, text mode")
put("DecFarEdge", "3 \\times 10^{-5}", "decisions: the upper end of the band about 1e-6 (10^-4.5), math mode")
put("DecNearTables", intnum(rows["near"]["n"]), "decisions: tables with p of reference from 0.01 to 0.2, math mode")
put("DecAboveTables", intnum(sum(d["band"] == "above" for d in dec)), "decisions: tables with p of reference above 0.2 "
    "(in no band), math mode")
src = {s_: sum(ref_p(d)[1] == s_ for d in dec) for s_ in ("exact", "fourier", "asymptotic")}
put("DecRefExact", intnum(src["exact"]), "decisions: tables whose p of reference is the exact p, math mode")
put("DecRefFourier", intnum(src["fourier"]), "decisions: tables whose p of reference is the Fourier interval of 10 s "
    "(width <= 20%), math mode")
put("DecRefAsym", intnum(src["asymptotic"]), "decisions: tables whose p of reference is the asymptotic p, math mode")
put("DecRefAsymFar", intnum(sum(ref_p(d)[1] == "asymptotic" and d["band"] in ("1e-06", "1e-12") for d in dec)),
    "decisions: of these, the tables in the bands about 1e-6 and 1e-12, math mode")
for band, nm in zip(BANDS, ("Near", "Three", "Six", "Twelve")):
    put(f"DecYoung{nm}", pct(rows[band]["young"]), f"decisions, p {BAND_LABEL[band]}: share of the tables where "
        f"Young's bound alone settles the decision at 0.05, in percent, text mode")
    put(f"DecOne{nm}", pct(rows[band]["one"]), f"decisions, p {BAND_LABEL[band]}: share settled by the bounds with a "
        f"time limit of 1 s, in percent, text mode")
    put(f"DecTen{nm}", pct(rows[band]["ten"]), f"decisions, p {BAND_LABEL[band]}: share settled with a time limit of "
        f"10 s, in percent, text mode")
for size, nm in (("medium", "Small"), ("large", "Large")):
    r = rows[f"near|{size}"]
    put(f"DecOneNear{nm}", pct(r["one"]), f"decisions, p 0.01 to 0.2, the {'smaller' if size == 'medium' else 'larger'} "
        f"N of each shape: share settled with a time limit of 1 s, in percent, text mode")
    put(f"DecTenNear{nm}", pct(r["ten"]), f"decisions, p 0.01 to 0.2, the {'smaller' if size == 'medium' else 'larger'} "
        f"N of each shape: share settled with a time limit of 10 s, in percent, text mode")
ns = {size: ", ".join(f"{n}" for _, n in sorted({(tuple(d['shape']), d['N']) for d in dec if d['size'] == size}))
      for size in ("medium", "large")}
put("DecNSmall", ns["medium"], "decisions: the smaller N of each shape, in the order of DecShapes, text mode")
put("DecNLarge", ns["large"], "decisions: the larger N of each shape (beyond the 10-s frontier of the exact search), "
    "in the order of DecShapes, text mode")
# the tables of the band near 0.05 not settled in 10 s, by cause
unset = [d for d in near if not settles(*comb(d["runs"]["10"]))]
cause_period = [d for d in unset if d["runs"]["10"]["trace"] and d["runs"]["10"]["trace"][-1][5] >= 1]
put("DecNearUnset", intnum(len(unset)), "decisions, p 0.01 to 0.2: tables not settled in 10 s, math mode")
put("DecNearUnsetPeriod", intnum(len(cause_period)), "decisions, p 0.01 to 0.2: of these, the tables where the bound "
    "of the mass outside the period is >= 1, math mode")
put("DecNearUnsetShapes", ", ".join(f"${r} \\times {c}$, $N = {intnum(n)}$" for (r, c), n in
                                    sorted({(tuple(d["shape"]), d["N"]) for d in unset})),
    "decisions, p 0.01 to 0.2: the shapes and N of the tables not settled in 10 s, text mode")
put("DecYoungTimeMed", secs(float(np.median(ty))), "decisions: median time of Young's bound, text mode")
put("DecYoungTimeMax", secs(float(ty.max())), "decisions: largest time of Young's bound, text mode")
put("DecExactTables", intnum(exact_n), "decisions: tables with the exact p of the exact search, math mode")
put("DecExactViolations", intnum(exact_viol), "decisions: bounds on the wrong side of the exact p, math mode")
put("DecPeriodFail", intnum(len(fail_d)), "decisions: tables where the bound of the mass outside the period is >= 1 "
    "in a run (the Fourier method gives [0, 1]), math mode")
put("DecPeriodFailProb", intnum(sum(d["stat"] == "prob" for d in fail_d)),
    "decisions: the same, probability statistic only, math mode")
put("DecNoLattice", intnum(len(nolat)), "decisions: tables where the lattice is too large, math mode")

# ------------------------------------------------------------------ figure
fig, axes = plt.subplots(1, 3, figsize=(6.3, 2.5), gridspec_kw=dict(width_ratios=[1, 1.1, 0.95], wspace=0.5))
LEG = dict(loc="upper center", bbox_to_anchor=(0.5, -0.25), ncol=2, frameon=False, fontsize=6.5, handlelength=1.4,
           columnspacing=0.8, borderaxespad=0, labelspacing=0.25, handletextpad=0.4)

# (a) coverage: bound / p against p (the options of the library; lower bounds equal to 0 are not shown)
ax = axes[0]
pa = np.array([d["enum"]["p"] for d in cases])
fu = np.array([d["lib"]["fourier"]["hi"] / d["enum"]["p"] if d["lib"]["plan"]["ok"] else np.nan for d in cases])
fl = np.array([d["lib"]["fourier"]["lo"] / d["enum"]["p"] if d["lib"]["plan"]["ok"] else np.nan for d in cases])
yu = np.array([d["lib"]["young"]["hi"] / d["enum"]["p"] for d in cases])
ax.axhline(1, color=INK2, lw=0.6, zorder=1)
ax.scatter(pa, yu, s=4, color=EXIST, lw=0, alpha=0.8, label=r"Young, $p_+$", zorder=2)
ax.scatter(pa, fu, s=5, marker="^", color=OURS, lw=0, alpha=0.8, label=r"Fourier, $p_+$", zorder=3)
m = fl > 0
ax.scatter(pa[m], fl[m], s=5, marker="v", color="#163f73", lw=0, alpha=0.8, label=r"Fourier, $p_-$", zorder=3)
ax.set_xscale("log")
ax.set_yscale("log")
ax.set_ylim(1e-1, 2e4)
ax.set_xlabel(r"$p$ (full enumeration)")
ax.set_ylabel(r"bound $/\ p$")
ax.set_title("(a) Coverage", fontsize=8, loc="left")
ax.legend(markerscale=2, **LEG)
ax.grid(True, which="major", color=GRID, lw=0.4)

# (b) width against time: the smaller N of each shape where the lattice fits (X^2 solid, prob dashed)
ax = axes[1]
order = sorted({k[0] for k in wcase if (k[0], k[1]) in fits})
cmap = plt.get_cmap("viridis")
col = {s: cmap(0.88 * i / max(1, len(order) - 1)) for i, s in enumerate(order)}
nmin = {s: min(k[1] for k in wcase if k[0] == s and (k[0], k[1]) in fits) for s in order}
for k, v in sorted(wcase.items()):
    (shape, N, stat) = k
    if shape not in nmin or N != nmin[shape]:
        continue
    bs = sorted(v)
    ax.plot(bs, [max(fw(v[b]), 1e-4) for b in bs], color=col[shape], lw=0.9, ls="-" if stat == "chisq" else "--",
            marker="o", ms=1.8)
ax.axhline(0.02, color=MUTED, lw=0.5, ls=":")
ax.set_xscale("log")
ax.set_yscale("log")
ax.set_ylim(4e-3, 1.3)
ax.set_xlabel("time limit (s)")
ax.set_ylabel(r"$(p_+ - p_-)/p_+$ (Fourier)")
ax.set_title(r"(b) Width, $p$ near $0.05$", fontsize=8, loc="left")
hs = [Line2D([], [], color=col[s], lw=0.9, label=f"{s[0]}\u00d7{s[1]}, N = {nmin[s]}") for s in order]
hs += [Line2D([], [], color=INK2, lw=0.9, ls="-", label=r"$X^2$"), Line2D([], [], color=INK2, lw=0.9, ls="--",
                                                                         label="probability")]
ax.legend(handles=hs, **LEG)
ax.grid(True, which="major", color=GRID, lw=0.4)

# (c) decisions: share settled, by band of p
ax = axes[2]
BARS = ["near|medium", "near|large", "0.001", "1e-06", "1e-12"]
ypos = np.arange(len(BARS))[::-1]
parts = [("young", "Young alone", "#163f73"), ("one", "bounds, 1 s", OURS), ("ten", "bounds, 10 s", "#9cc3ee")]
left = np.zeros(len(BARS))
prev = np.zeros(len(BARS))
for key, lab, c in parts:
    v = np.array([rows[b][key] for b in BARS])
    inc = np.maximum(v - prev, 0)
    ax.barh(ypos, inc, left=left, color=c, height=0.62, label=lab)
    left = left + inc
    prev = np.maximum(prev, v)
ax.barh(ypos, 1 - left, left=left, color=GRID, height=0.62, label="not settled")
ax.set_yticks(ypos)
ax.set_yticklabels(["$0.01$ to $0.2$\nsmaller $N$", "$0.01$ to $0.2$\nlarger $N$", r"$\approx 10^{-3}$",
                    r"$\approx 10^{-6}$", r"$\approx 10^{-12}$"], fontsize=6.5)
ax.set_xlim(0, 1)
ax.set_xticks([0, 0.5, 1])
ax.set_xticklabels(["0", "50%", "100%"])
ax.set_xlabel(r"share of the tables ($\alpha = 0.05$)")
ax.set_title(r"(c) Decisions, by band of $p$", fontsize=8, loc="left")
for b, yv in zip(BARS, ypos):
    ax.text(1.02, yv, f"{rows[b]['n']}", va="center", ha="left", fontsize=6, color=INK2,
            transform=ax.get_yaxis_transform())
ax.legend(**LEG)
ax.spines["left"].set_visible(False)
ax.tick_params(axis="y", length=0)

FIG.parent.mkdir(exist_ok=True)
fig.savefig(FIG, bbox_inches="tight", pad_inches=0.02)

# load of the machine during the timing runs (1-min load average after each run of parts 2 and 3)
loads = [d["loadavg"] for d in width_runs] + [r["loadavg"] for d in dec for r in d["runs"].values()]
put("LoadLo", f"{min(loads):.0f}", "smallest load average (1 min) after a timing run (parts 2 and 3), text mode")
put("LoadHi", f"{max(loads):.0f}", "largest load average (1 min) after a timing run (parts 2 and 3), text mode")
put("LoadMed", f"{np.median(loads):.0f}", "median load average (1 min) after a timing run (parts 2 and 3), text mode")

OUT.write_text("\n".join(LINES) + "\n")
print("\n".join(LINES))
for b, r in rows.items():
    print(b, {k: (round(float(v), 3) if not isinstance(v, dict) else v) for k, v in r.items()})
print("exact checks", exact_n, "violations", exact_viol, "period fails", len(fail_d), "no lattice", len(nolat),
      "skipped", len(skipped))
