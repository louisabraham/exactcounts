#!/usr/bin/env python3
"""Section 5: correctness table, time against n (figure), largest n in 10 s (table), fitted exponents (table).

Reads benchmarks/results/{frontier.jsonl, frontier_max_n_10s.json, correctness.json, frontier_errors.json}
and benchmarks/operation_counts/results/exponents.csv; writes figures/fig_scaling.pdf,
generated/table_correctness.tex, generated/table_frontier.tex, generated/table_exponents.tex,
generated/numbers_benchmark.tex.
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
from matplotlib.patheffects import withStroke  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
RES = REPO / "benchmarks" / "results"
FIG = REPO / "paper" / "figures"
GEN = REPO / "paper" / "generated"
import sys as _sys
_sys.path.insert(0, str(Path(__file__).resolve().parent))
from fisher_exponents import exponents as _fisher_exponents  # noqa: E402
FISHER_EXP = _fisher_exponents()

INK, INK2, MUTED, GRID = "#1d1d1b", "#52514e", "#898781", "#e4e4e0"
OURS, EXIST = "#2a78d6", "#eb6834"
# the order of the tests in the whole paper: multinomial test, 2 x k table, r x c table, ordered categories (KS),
# Mann-Whitney with ties, Barnard (the benchmark has no case for Boschloo's test)
NAMES = {"gof": "Multinomial test", "t2k": r"$2 \times k$ table", "rxc": r"$r \times c$ table", "ks1": "KS, multinomial",
         "ks2": r"KS, $2 \times k$ table", "ranks": "Mann-Whitney, ties", "barnard": r"Barnard, $2 \times 2$"}
TEXNAMES = {**NAMES, "ranks": "Mann--Whitney, ties"}
ORDER = list(NAMES)
TOOLS = {"gof": "ExactMultinom", "t2k": r"\texttt{fisher.test}", "rxc": r"\texttt{fisher.test}",
         "ranks": r"\texttt{wilcox.test}, \texttt{coin}", "ks1": r"\texttt{KSgeneral}", "ks2": r"\texttt{ks.test}",
         "barnard": r"SciPy \texttt{barnard\_exact}"}
def mw_L(k, N):
    """L = log(2/eta) of the dynamic programming of the Mann-Whitney test, eta = 1e-25 / D
    (core/exactcounts/ranks.hpp, Proposition prop:rankdp), with n1 = N/2 as in the benchmark."""
    n1 = N // 2
    D = k * (n1 + 1) * (2 * n1 * N + 1) + (n1 + 1) * (N + k)
    return math.log(2 * D / 1e-25)


def bound(fam, s):
    """The proved cost of our method at a fixed level, for the statistic of the benchmark: (a, b) for
    n^a (log n)^b, "dp" for the dynamic programming of the Mann-Whitney test, or None (no bound)."""
    if fam == "gof":  # X^2: Theorem 1 (k <= 4), Theorem 2 (k >= 5, with log n)
        return ((s - 2) / 2, 0) if s <= 4 else (math.ceil(s / 2) / 2, 1)
    if fam == "t2k":  # probability statistic: Proposition 2(a) for k = 3, Theorem 4 for k >= 4
        if s == 2:
            return None
        if s == 3:
            return (0.5, 0)
        a = math.ceil(s / 2) / 2
        return (a, a + 1)  # (N (log 1/p + log N))^a log N at a fixed p
    if fam == "rxc":
        r, c = s
        if (r, c) == (3, 3):  # Proposition 2(b), probability statistic
            return (1.5, 1.5)
        a = (r - 1) * math.ceil(c / 2) / 2
        return (a, a + 1)
    if fam in ("ks1", "ks2"):
        return (1, 0)
    if fam == "ranks":  # Proposition 3 (k <= 6), Proposition 4 (k >= 7)
        if s <= 6:
            a = math.ceil(s / 2) / 2
            return (a, a + 1)
        return "dp"
    if fam == "barnard":
        return (1.5, 0)
    return None


def bound_log(fam, s, n):
    """log of the bound at n (up to a constant)."""
    b = bound(fam, s)
    if b == "dp":
        L = mw_L(s, n)
        return 2 * math.log(n) + math.log(L) + math.log(min(n, math.sqrt(s * n * L)))
    a, e = b
    return a * math.log(n) + e * math.log(math.log(n))


def bound_tex(fam, s):
    b = bound(fam, s)
    v = "N" if fam in ("t2k", "rxc", "ranks", "ks2") else "n"
    if b is None:
        return "---"
    if b == "dp":
        return f"${v}^2L\\min({v}, \\sqrt{{kL{v}}})$"
    a, e = b
    pa = f"{v}^{{{a:g}}}" if a != 1 else v
    pe = "" if e == 0 else (f"\\log {v}" if e == 1 else f"\\log^{{{e:g}}} {v}")
    return f"${pa}{pe}$"


EXISTING_BOUND = {"gof": lambda s: f"$n^{{{(s - 1) / 2:g}}}$" if s != 3 else "$n$", "ks1": lambda s: "$n^2\\log n$", "ks2": lambda s: "$N^2$",
                  "ranks": lambda s: "$N^4$", "barnard": lambda s: "$n^2$"}

plt.rcParams.update({"font.family": "serif", "font.size": 8, "axes.edgecolor": "#c3c2b7",
                     "axes.linewidth": 0.6, "xtick.color": INK2, "ytick.color": INK2,
                     "axes.labelcolor": INK, "legend.fontsize": 7, "xtick.labelsize": 7,
                     "ytick.labelsize": 7, "axes.spines.top": False, "axes.spines.right": False,
                     "pdf.fonttype": 42})


def shape_label(fam, s):
    if fam == "rxc":
        return f"{s[0]}x{s[1]}"
    if fam == "barnard":
        return ""
    return f"k={s}"


def load_points():
    pts = defaultdict(list)
    for line in open(RES / "frontier.jsonl"):
        d = json.loads(line)
        pts[(d["family"], json.dumps(d["shape"]), d["tool"])].append(d)
    for v in pts.values():
        v.sort(key=lambda d: d["n"])
    return pts


def fit_points(ds):
    """The points of the fit: the doubling points (n a power of 2) with time >= 1 ms, at most the 5 largest n.

    The bisection points near the time limit cover a factor of only 1.1 to 1.5 in n, so they are not used."""
    return [d for d in ds if d["status"] == "ok" and d["t"] and d["t"] >= 1e-3 and d["n"] & (d["n"] - 1) == 0][-5:]


def slope(ds):
    """Exponent of n fitted on fit_points(ds), or None with fewer than 3 points."""
    xy = [(math.log(d["n"]), math.log(d["t"])) for d in fit_points(ds)]
    if len(xy) < 3:
        return None
    x, y = np.array(xy).T
    return float(np.polyfit(x, y, 1)[0])


def bound_slope(fam, s, ns):
    """Exponent of the bound (with its log factors) fitted on the same n."""
    if bound(fam, s) is None or len(ns) < 3:
        return None
    x = np.log(np.array(ns, float))
    y = np.array([bound_log(fam, s, n) for n in ns])
    return float(np.polyfit(x, y, 1)[0])


def load_errors():
    """(family, shape) -> (kind, n, message) of the point where the search of the existing tool stopped with an error."""
    path = RES / "frontier_errors.json"
    if not path.exists():
        return {}
    return {(d["family"], json.dumps(d["shape"])): (d["kind"], d["n"], d["message"]) for d in json.load(open(path))}


# the errors of the existing tools: mark in the tables and in the figure
ERROR_MARK = {"FEXACT error 501": "a", "integer overflow": "b", "not suited for this many outcomes": "c"}


def error_mark(msg):
    for k, v in ERROR_MARK.items():
        if k in msg:
            return v
    raise ValueError(f"unknown error of an existing tool: {msg}")


SHOW = {"gof": [3, 5, 8, 12], "t2k": [3, 6, 10], "rxc": [[3, 3], [4, 4], [6, 6]], "ks1": [10, 50], "ks2": [10, 50],
        "ranks": [3, 10, 50], "barnard": [2]}


def spread_labels(fig, texts, pad=1.0):
    """Moves the texts of one panel up or down (in display units) until their boxes do not overlap."""
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    for _ in range(200):
        moved = False
        boxes = [t.get_window_extent(r) for t in texts]
        order = sorted(range(len(texts)), key=lambda i: boxes[i].y0)
        for a in range(len(order)):
            for b in range(a + 1, len(order)):
                i, j = order[a], order[b]
                bi, bj = boxes[i], boxes[j]
                if bi.x1 > bj.x0 and bj.x1 > bi.x0 and bi.y1 + pad > bj.y0 and bj.y1 + pad > bi.y0:
                    d = (bi.y1 + pad - bj.y0) / 2 + 0.5  # move the two boxes apart, half each
                    for t, sgn in ((texts[i], -1), (texts[j], 1)):
                        x, y = t.get_position()
                        X, Y = t.axes.transData.transform((x, y))
                        t.set_position(t.axes.transData.inverted().transform((X, Y + sgn * d)))
                    moved = True
                    boxes = [t.get_window_extent(r) for t in texts]
        if not moved:
            return


def fig_scaling(pts, errors):
    """Time against n. Labels: the shape and the fitted exponent of each tool (ours / existing); x: the existing
    tool fails at this n (an error, not the time limit)."""
    fams = ORDER
    fig, axes = plt.subplots(2, 4, figsize=(6.26, 3.9), sharey=True)
    cmap = plt.get_cmap("viridis")
    for ax, fam in zip(axes.flat, fams):
        shapes = SHOW[fam]
        labels, texts = [], []
        for i, s in enumerate(shapes):
            col = cmap(0.1 + 0.65 * i / max(1, len(shapes) - 1))
            ends = {}
            for tool, ls in (("ours", "-"), ("existing", "--")):
                ds = [d for d in pts.get((fam, json.dumps(s), tool), []) if d["status"] == "ok"
                      and d["n"] & (d["n"] - 1) == 0]  # the doubling points; the bisection points make small breaks
                if ds:
                    ax.plot([d["n"] for d in ds], [d["t"] for d in ds], ls, color=col, lw=1.0)
                    ends[tool] = ds[-1]
            err = errors.get((fam, json.dumps(s)))
            if err and err[0] == "failure" and "existing" in ends:
                ax.plot(err[1], ends["existing"]["t"], "x", color=col, ms=4, mew=1.0, zorder=6)
            so, se = (slope(pts.get((fam, json.dumps(s), t), [])) for t in ("ours", "existing"))
            lab = shape_label(fam, s)
            sl = "/".join("--" if v is None else f"{v:.1f}" for v in (so, se))
            text = f"{lab}: {sl}" if lab else sl
            if "ours" in ends:
                labels.append([ends["ours"]["n"] * 1.15, ends["ours"]["t"], text, col])
        for x, y, text, col in labels:
            texts.append(ax.text(x, y, text, fontsize=5.8, color=col, va="center", zorder=5,
                                 path_effects=[withStroke(linewidth=1.5, foreground="white")]))
        ax.texts_to_spread = texts
        ax.set_xscale("log"); ax.set_yscale("log")
        ax.set_ylim(1e-6, 30)
        ax.set_xlim(right=ax.get_xlim()[1] * 30)  # room for the labels
        ax.axhline(1.0, color=GRID, lw=0.6)
        ax.set_title(NAMES[fam], fontsize=8, pad=3)
        ax.set_xlabel("$n$", labelpad=0)
        ax.grid(True, color=GRID, lw=0.3)
    for ax in axes[:, 0]:
        ax.set_ylabel("time per p-value (s)")
    ax = axes.flat[-1]
    ax.axis("off")
    ax.legend(handles=[Line2D([], [], color=INK2, lw=1, label="ours"),
                       Line2D([], [], color=INK2, lw=1, ls="--", label="existing exact tool"),
                       Line2D([], [], color=INK2, ls="none", marker="x", ms=4, label="existing tool fails"),
                       Line2D([], [], color="none", label="labels: shape: fitted\nexponent, ours/existing")],
              loc="center", frameon=False, handlelength=2.2)
    fig.tight_layout(w_pad=0.4, h_pad=0.8)
    for ax in axes.flat:
        if getattr(ax, "texts_to_spread", None):
            spread_labels(fig, ax.texts_to_spread)
    fig.savefig(FIG / "fig_scaling.pdf")
    plt.close(fig)


def fmt_n(v):
    if v is None:
        return "---"
    return f"{v:,}".replace(",", "\\,")


def fmt_ratio(r):
    return f"{r:,.0f}".replace(",", "\\,") if r >= 10 else f"{r:.1f}"


def table_frontier(front, errors):
    """Returns {(family, shape): (ratio, kind)}, kind: "capped" (ours reached 2^23: the ratio is a lower bound),
    "failure" (the search of the existing tool stopped at an error of the tool) or "time"."""
    by = defaultdict(dict)
    for d in front:
        by[(d["family"], json.dumps(d["shape"]))][d["tool"]] = d
    lines, ratios = [], {}
    for fam in ORDER:
        keys = sorted([k for k in by if k[0] == fam], key=lambda k: json.loads(k[1]) if fam != "rxc" else tuple(json.loads(k[1])))
        first = True
        for k in keys:
            o, e = by[k].get("ours", {}), by[k].get("existing", {})
            mo, me = o.get("max_n"), e.get("max_n")
            s = json.loads(k[1])
            sl = f"${s[0]} \\times {s[1]}$" if fam == "rxc" else ("" if fam == "barnard" else f"$k = {s}$")
            err = errors.get(k)
            fail = err is not None and err[0] == "failure"
            mark = f"$^{error_mark(err[2])}$" if fail else ""
            r = (mo / me) if (mo and me) else None
            if o.get("capped") and e.get("capped"):
                r = None
            if r is not None:
                ratios[k] = (r, "failure" if fail else ("capped" if o.get("capped") else "time"))
            mo_s = "$\\geq 2^{23}$" if o.get("capped") else fmt_n(mo)
            me_s = (("$\\geq 2^{23}$" if e.get("capped") else fmt_n(me)) if me else f"none{mark}")
            if me:
                me_s += mark
            r_s = "" if r is None else ("$\\geq$ " if o.get("capped") else "") + fmt_ratio(r) + mark
            lines.append(f"{TEXNAMES[fam] if first else ''} & {TOOLS[fam] if first else ''} & {sl} & {me_s} & {mo_s} & "
                         f"{r_s} \\\\")
            first = False
        lines.append("\\addlinespace")
    tex = ("\\begin{tabular}{lllrrr}\n\\toprule\n"
           "Test & Existing exact tool & Shape & \\multicolumn{2}{c}{Largest $n$ in 10~s} & Ratio \\\\\n"
           "\\cmidrule(lr){4-5}\n & & & existing & ours & \\\\\n\\midrule\n"
           + "\n".join(lines[:-1]) + "\n\\bottomrule\n\\end{tabular}\n")
    (GEN / "table_frontier.tex").write_text(tex)
    return ratios


def table_exponents(pts):
    """Fitted exponents of the time against the slope of the proved bound on the same n (Appendix C).
    Returns {(family, shape): (fitted ours, slope of the bound, fitted existing)}."""
    rows, out = [], {}
    shapes = defaultdict(set)
    for fam, s, tool in pts:
        shapes[fam].add(s)
    for fam in ORDER:
        keys = sorted(shapes[fam], key=lambda k: json.loads(k) if fam != "rxc" else tuple(json.loads(k)))
        first = True
        for k in keys:
            s = json.loads(k)
            ours, ex = pts.get((fam, k, "ours"), []), pts.get((fam, k, "existing"), [])
            fo, fe = slope(ours), slope(ex)
            if fam in ("t2k", "rxc"):  # fisher.test: the fit on the finer grid of fisher_exponents.py
                fe = FISHER_EXP.get((2, s) if fam == "t2k" else tuple(s), fe)
            if fo is None and fe is None:
                continue
            ns = [d["n"] for d in fit_points(ours)]
            bs = bound_slope(fam, s, ns) if fo is not None else None
            out[(fam, k)] = (fo, bs, fe)
            sl = f"${s[0]} \\times {s[1]}$" if fam == "rxc" else ("" if fam == "barnard" else f"$k = {s}$")
            rng = f"{fmt_n(ns[0])}--{fmt_n(ns[-1])}" if fo is not None else ""
            f2 = (lambda v: "---" if v is None else f"{v:.2f}")
            eb = EXISTING_BOUND.get(fam, lambda s: "---")(s)
            # columns: range, bound, slope of the bound, measured slope (ours) | measured slope, bound (existing):
            # each comparison (bound against time, ours against existing) is between two adjacent columns
            rows.append(f"{TEXNAMES[fam] if first else ''} & {sl} & {rng} & {bound_tex(fam, s) if fo is not None else ''}"
                        f" & {f2(bs)} & {f2(fo)} & {f2(fe)} & {eb} \\\\")
            first = False
        rows.append("\\addlinespace")
    tex = ("\\begin{tabular}{llrlrrrl}\n\\toprule\n"
           "Test & Shape & \\multicolumn{4}{c}{Ours} & \\multicolumn{2}{c}{Existing tool} \\\\\n"
           "\\cmidrule(lr){3-6}\\cmidrule(lr){7-8}\n"
           " & & range of $n$ & bound & \\shortstack{slope of\\\\the bound} & \\shortstack{measured\\\\slope} & \\shortstack{measured\\\\slope} & bound \\\\\n\\midrule\n"
           + "\n".join(rows[:-1]) + "\n\\bottomrule\n\\end{tabular}\n")
    (GEN / "table_exponents.tex").write_text(tex)
    return out


def table_correctness(c):
    def err(v):  # 1.2e-15 -> $1.2 \times 10^{-15}$
        m, e = f"{v:.1e}".split("e")
        return f"${m} \\times 10^{{{int(e)}}}$"

    rows = [("Multinomial test, $X^2$", "gof_chisq"), ("Multinomial test, $G$", "gof_llr"),
            ("Multinomial test, probability", "gof_prob"), (r"$2 \times k$ table ($X^2$ and probability)", "t2k"),
            (r"$r \times c$ table ($X^2$ and probability)", "rxc"), ("KS, multinomial", "ks1"), (r"KS, $2 \times k$ table", "ks2"),
            ("Cram\\'er--von Mises", "cvm"), ("Cram\\'er--von Mises, grid (bounds)", "cvm_grid"), ("Watson", "watson"),
            ("Mann--Whitney, ties", "ranks")]
    lines = []
    for a, b in rows:
        if b not in c:
            continue
        e = c[b]
        if b == "cvm_grid":  # the certified bounds of the grid; below 1e-12: the rounding of the sums of probabilities
            out = "none" if e["max_outside_bounds"] < 1e-12 else err(e["max_outside_bounds"])
            lines.append(f"{a} & {e['cases']} & value outside the bounds: {out}; median width ${e['median_width']:.3f}$ \\\\")
            continue
        cell = err(e["max_abs_error"])
        if e.get("exact", e["cases"]) < e["cases"]:  # some results are bounds
            cell += f" ({e['exact']} exact)"
        lines.append(f"{a} & {e['cases']} & {cell} \\\\")
    (GEN / "table_correctness.tex").write_text(
        "\\begin{tabular}{lrl}\n\\toprule\nTest & Cases & Largest absolute error \\\\\n\\midrule\n" + "\n".join(lines)
        + "\n\\bottomrule\n\\end{tabular}\n")


def put(M, name, value, what):
    assert name.isalpha(), name
    M[name] = (value, what)


def main():
    M = {}
    if (RES / "correctness.json").exists():
        c = json.load(open(RES / "correctness.json"))
        table_correctness(c)
        worst = max(v["max_abs_error"] for k, v in c.items() if "max_abs_error" in v)
        put(M, "CorrectMaxErr", f"10^{{{math.floor(math.log10(worst)) + 1}}}",
            "math mode: power of ten above the largest absolute error against full enumeration (Table tab:correct)")
    errors = load_errors()
    if (RES / "frontier.jsonl").exists():
        pts = load_points()
        fig_scaling(pts, errors)
        sl = {}
        for (fam, s, tool), ds in pts.items():
            v = slope(ds)
            if v is not None:
                sl[f"{fam}|{s}|{tool}"] = v
        json.dump(sl, open(GEN / "benchmark_slopes.json", "w"), indent=1)
        # fitted exponents of fisher.test (no bound is known): Table tab:map and Section 5.2
        for k, nm in ((3, "TwoThree"), (4, "TwoFour"), (5, "TwoFive"), (6, "TwoSix")):
            put(M, f"ExpFisher{nm}", f"{FISHER_EXP.get((2, k), sl[f't2k|{k}|existing']):.1f}", f"fitted exponent of the time of fisher.test, 2 x {k} tables")
        for s, nm in (([3, 3], "ThreeThree"), ([4, 4], "FourFour")):
            put(M, f"ExpFisher{nm}", f"{FISHER_EXP.get(tuple(s), sl[f'rxc|{json.dumps(s)}|existing']):.1f}", f"fitted exponent of fisher.test, {s[0]} x {s[1]} tables")
        # fitted exponents of our time against the slope of the bound (idea: table_exponents)
        ex = table_exponents(pts)
        TOL = 0.3
        both = {k: v for k, v in ex.items() if v[0] is not None and v[1] is not None}
        above = sorted(k for k, v in both.items() if v[0] > v[1] + TOL)
        put(M, "ExpShapes", len(both), "shapes with a fitted exponent of our time and a proved bound")
        put(M, "ExpTol", f"{TOL:.1f}", "tolerance on the exponents")
        put(M, "ExpAgree", len(both) - len(above), "shapes whose fitted exponent is at most the slope of the bound plus the tolerance")
        put(M, "ExpBelow", sum(v[0] < v[1] - TOL for v in both.values()), "shapes whose fitted exponent is below the slope of the bound minus the tolerance")
        dp = [k for k in above if k[0] == "ranks"]
        assert above == sorted([("t2k", "12")] + dp) and dp, f"the shapes above the bound have changed: {above}"
        put(M, "ExpTwoTwelveFit", f"{both[('t2k', '12')][0]:.1f}", "2 x 12 tables: fitted exponent")
        put(M, "ExpTwoTwelveBound", f"{both[('t2k', '12')][1]:.1f}", "2 x 12 tables: slope of the bound on the same n")
        ks = sorted(int(k[1]) for k in dp)
        put(M, "ExpRanksDpKLo", ks[0], "Mann-Whitney, dynamic programming above the bound: fewest levels")
        put(M, "ExpRanksDpKHi", ks[-1], "the same: most levels")
        put(M, "ExpRanksDpFitLo", f"{min(both[k][0] for k in dp):.1f}", "these shapes: smallest fitted exponent")
        put(M, "ExpRanksDpFitHi", f"{max(both[k][0] for k in dp):.1f}", "these shapes: largest fitted exponent")
        put(M, "ExpRanksDpBoundLo", f"{min(both[k][1] for k in dp):.1f}", "these shapes: smallest slope of the bound")
        put(M, "ExpRanksDpBoundHi", f"{max(both[k][1] for k in dp):.1f}", "these shapes: largest slope of the bound")
        for s, nm in (([3, 3], "ThreeThree"), ([4, 4], "FourFour")):
            fo, bs, _ = both[("rxc", json.dumps(s))]
            put(M, f"Exp{nm}Fit", f"{fo:.2f}", f"{s[0]} x {s[1]} tables: fitted exponent of our time")
            put(M, f"Exp{nm}Bound", f"{bs:.2f}", f"{s[0]} x {s[1]} tables: slope of the bound with its log factors on the same N")
        # 3 x 3 tables at a fixed p near 1e-3 (benchmarks/operation_counts, probability statistic)
        import csv
        rows = list(csv.DictReader(open(REPO / "benchmarks/operation_counts/results/exponents.csv")))
        (r33,) = [r for r in rows if r["shape"] == "3x3" and r["stat"] == "prob" and r["level"] == "0.001"]
        put(M, "ExpThreeThreeFixedP", r33["t_exp"], "3 x 3 tables, probability statistic, p near 1e-3: fitted exponent of the time")
        lo, hi = r33["t_range"].split()[0].split("-")
        put(M, "ExpThreeThreeFixedPNLo", fmt_n(int(lo)), "the same: smallest N of the fit")
        put(M, "ExpThreeThreeFixedPNHi", fmt_n(int(hi)), "the same: largest N of the fit")
        # agreement of the p-values of the two tools on the same cases
        diffs = []
        by = defaultdict(dict)
        for (fam, s, tool), ds in pts.items():
            for d in ds:
                by[(fam, s, d["n"])][tool] = d
        fam_d = defaultdict(float)
        for k, v in by.items():
            if "ours" in v and "existing" in v and k[0] != "barnard":
                for a, b_, sa, sb in zip(v["ours"]["p"], v["existing"]["p"], v["ours"]["statuses"], v["existing"]["statuses"]):
                    if sa == "ok" and sb == "ok" and a is not None and b_ is not None:
                        diffs.append(abs(a - b_))
                        fam_d[k[0]] = max(fam_d[k[0]], abs(a - b_))
        put(M, "AgreeCases", len(diffs), "cases where both tools give a p-value")

        def sci(v):
            e = math.floor(math.log10(v)) if v > 0 else 0
            return f"10^{{{e + 1}}}" if v > 0 else "0"
        for f, v in fam_d.items():
            nm = {"gof": "Gof", "t2k": "Table", "rxc": "Rxc", "ranks": "Ranks", "ks1": "KsOne", "ks2": "KsTwo"}[f]
            put(M, "Agree" + nm, f"${sci(v)}$", f"{f}: power of ten above the largest difference of the p-values of the two tools")
    if (RES / "frontier_max_n_10s.json").exists():
        front = json.load(open(RES / "frontier_max_n_10s.json"))
        ratios = table_frontier(front, errors)
        speed = {k: r for k, (r, kind) in ratios.items() if kind != "failure"}
        put(M, "FrontierRatioMin", f"{min(speed.values()):.1f}", "smallest ratio of the largest n, ours / existing, not stopped by an error")
        put(M, "FrontierRatioMax", f"{max(speed.values()):,.0f}".replace(",", "\\,"), "largest such ratio (a lower bound when ours reached 2^23)")
        ksr = [r for k, r in speed.items() if k[0] in ("ks1", "ks2")]
        put(M, "FrontierKsMin", f"{math.floor(min(ksr))}", "KS: smallest ratio of the largest n (ours reached 2^23, so a lower bound)")
        small = {k: r for k, r in speed.items() if (k[0] == "rxc" and math.prod(json.loads(k[1])) >= 16)
                 or (k[0] == "t2k" and int(k[1]) >= 12) or (k[0] == "ranks" and int(k[1]) >= 7)}
        put(M, "FrontierSmallMin", f"{min(small.values()):.1f}", "r x c tables with rc >= 16, 2 x k with k >= 12, Mann-Whitney with k >= 7: smallest ratio")
        put(M, "FrontierSmallMax", f"{max(small.values()):.1f}", "the same: largest ratio")
        assert max(small.values()) < min(r for k, r in speed.items() if k not in small and ratios[k][1] != "capped"), \
            "the group of the smallest gains has changed"  # a capped ratio is only a lower bound
        # tables: time of fisher.test / our time, at the largest N that fisher.test solved (2 x 2 left out: Fisher's
        # formula, not the network algorithm); our time at this N is interpolated in log-log between our points
        P = load_points()

        def time_at(ds, n):
            ok = [(d["n"], d["t"]) for d in ds if d["status"] == "ok" and d["t"]]
            for (a, ta), (b, tb) in zip(ok, ok[1:]):
                if a <= n <= b:
                    w = 0.0 if a == b else (math.log(n) - math.log(a)) / (math.log(b) - math.log(a))
                    return math.exp(math.log(ta) + w * (math.log(tb) - math.log(ta)))
            return None
        tr = {}
        for (fam, sh, tool), ds in P.items():
            if tool != "existing" or fam not in ("rxc", "t2k") or (fam == "t2k" and sh == "2"):
                continue
            ok = [d for d in ds if d["status"] == "ok" and d["t"]]
            to = time_at(P[(fam, sh, "ours")], ok[-1]["n"]) if ok else None
            if to:
                tr[(fam, sh)] = ok[-1]["t"] / to
        fast = {k: r for k, r in tr.items() if r >= 10}
        slow = {k: r for k, r in tr.items() if r < 10}
        assert all(errors.get(k, ("",))[0] == "failure" for k in slow), "a table shape with a small time ratio is not a failure"
        put(M, "TabTimeShapes", len(tr), "table shapes larger than 2 x 2 with a time ratio")
        put(M, "TabTimeFast", len(fast), "the same, with a time ratio of at least 10")
        put(M, "TabTimeLo", f"{min(fast.values()):.0f}", "time of fisher.test / our time at the largest N that it solved: smallest of these")
        put(M, "TabTimeHi", f"{float(f'{max(fast.values()):.2g}'):,.0f}".replace(",", "\\,"), "the same: largest (2 significant digits)")
        sl = sorted(slow.items(), key=lambda kv: kv[1])
        tex_shape = lambda k: (f"${json.loads(k[1])[0]} \\times {json.loads(k[1])[1]}$" if k[0] == "rxc" else f"$2 \\times {k[1]}$")
        put(M, "TabTimeSlowShapes", " and ".join(tex_shape(k) for k, _ in sl), "the shapes with a time ratio below 10")
        put(M, "TabTimeSlowRatios", " and ".join(f"{r:.0f}" for _, r in sl), "their time ratios, in the same order")
        # the errors of the existing tools (frontier_errors.py)
        fails = {k: v for k, v in errors.items() if v[0] == "failure"}
        assert {error_mark(v[2]) for v in fails.values()} == set(ERROR_MARK.values())
        n501 = sorted({(k, v[1]) for k, v in fails.items() if error_mark(v[2]) == "a"})
        assert [k for k, _ in n501] == [("rxc", "[3, 3]"), ("t2k", "3"), ("t2k", "4")], n501
        put(M, "FailFexactTwoK", fmt_n(dict(n501)[("t2k", "3")]), "fisher.test: FEXACT error 501 for 2 x 3 and 2 x 4 tables from this N")
        last = max(by[("t2k", json.dumps(d["shape"]), d["max_n"])]["existing"]["t"] for d in front
                   if d["family"] == "t2k" and d["shape"] in (3, 4) and d["tool"] == "existing")
        put(M, "FailFexactTwoKTime", f"{last:.2f}", "fisher.test, 2 x 3 and 2 x 4 tables: the larger time (s) at the largest N before the error")
        assert dict(n501)[("t2k", "3")] == dict(n501)[("t2k", "4")]
        put(M, "FailFexactThreeThree", fmt_n(dict(n501)[("rxc", "[3, 3]")]), "fisher.test: FEXACT error 501 for 3 x 3 tables at this N")
        ov = {k: v[1] for k, v in fails.items() if error_mark(v[2]) == "b"}
        assert sorted(ov) == [("rxc", "[3, 10]"), ("rxc", "[6, 6]"), ("t2k", "20")], ov
        put(M, "FailOverflowTwoTwenty", ov[("t2k", "20")], "fisher.test: integer overflow in one of the 3 cases, 2 x 20 tables, at this N")
        put(M, "FailOverflowThreeTen", ov[("rxc", "[3, 10]")], "the same, 3 x 10 tables")
        put(M, "FailOverflowSixSix", ov[("rxc", "[6, 6]")], "the same, 6 x 6 tables (two of the 3 cases)")
        em = sorted((k, v[1]) for k, v in fails.items() if error_mark(v[2]) == "c")
        assert [int(k[1]) for k, _ in em] == [16, 20] and {n for _, n in em} == {16}, em
        put(M, "FailExactMultinomK", 16, "ExactMultinom: error (exact method not suited for this many outcomes) from this k, at n = 16")
    (GEN / "numbers_benchmark.tex").write_text("% written by paper/scripts/benchmark.py\n" + "".join(
        f"\\newcommand{{\\{k}}}{{{v}}} % {w}\n" for k, (v, w) in M.items()))
    print("\n".join(f"{k} = {v}" for k, (v, w) in M.items()))


if __name__ == "__main__":
    main()
