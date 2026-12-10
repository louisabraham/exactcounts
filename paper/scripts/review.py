#!/usr/bin/env python3
"""Section 5 (review of current practice) and Figure 1: all families together.

Reads data/published_tests/published_tests.json and
experiments/bench/results/frontier_max_n_10s.json; writes
  figures/fig_hero.pdf       published test sizes against the 10-s frontier of each tool
  figures/fig_pvalues.pdf    approximate against exact p-value, and their ratio
  figures/fig_times.pdf      time of the existing exact tool against ours, on published tests
  generated/numbers_review.tex, generated/review_numbers.json
"""
import json
import math
import statistics
from collections import Counter, defaultdict
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
DATA = REPO / "data" / "published_tests" / "published_tests.json"
BUDGET = 10  # seconds: the time limit of Figure 1
FRONT = REPO / "experiments" / "bench" / "results" / f"frontier_max_n_{BUDGET}s.json"
FIG = REPO / "paper" / "figures"
GEN = REPO / "paper" / "generated"
FIG.mkdir(exist_ok=True)
GEN.mkdir(exist_ok=True)

LIMIT, INSTANT = 60.0, 1.0
INK, INK2, MUTED, GRID = "#1d1d1b", "#52514e", "#898781", "#e4e4e0"
OURS, EXIST = "#2a78d6", "#eb6834"
FAM = {  # dataset family -> (label, color, marker)
    "gof_multinomial": ("goodness of fit", "#2a78d6", "o"),
    "contingency_2xk": (r"$2 \times k$ table", "#1baf7a", "s"),
    "contingency_rxc": (r"$r \times c$ table", "#8a5cd1", "P"),
    "rank_ties": ("rank test, ties", "#eda100", "^"),
    "ks_discrete": ("ordered categories", "#e34948", "v"),
    "maxz_box": (r"largest $|z|$", "#898781", "D"),
    "unconditional_2x2": ("Barnard, Boschloo", "#52514e", "X"),
}
FIELD = {"genetics", "ecology", "medicine", "economics", "genetics_h", "medicine_h", "ecology_h",
         "psych_h", "econ_h", "vetagri_h", "dentsport_h"}

plt.rcParams.update({"font.family": "serif", "font.size": 8, "axes.edgecolor": "#c3c2b7",
                     "axes.linewidth": 0.6, "xtick.color": INK2, "ytick.color": INK2,
                     "axes.labelcolor": INK, "legend.fontsize": 7, "xtick.labelsize": 7,
                     "ytick.labelsize": 7, "axes.spines.top": False, "axes.spines.right": False,
                     "pdf.fonttype": 42})

def save(fig, name):
    """Save a figure; scatter markers become a 600 dpi bitmap so that printers do not run out of memory."""
    from matplotlib.collections import PathCollection
    for ax in fig.axes:
        for c in ax.collections:
            if isinstance(c, PathCollection):
                c.set_rasterized(True)
    fig.savefig(FIG / name, dpi=600)


ALL_ROWS = json.load(open(DATA))["rows"]
TABLE_FAMILIES = ("contingency_2xk", "contingency_rxc", "unconditional_2x2")


def small_table(r):
    """2 x 2, 2 x 3 and 3 x 2 tables: left out of the timing results only (trivial cases, explicit formula)."""
    if r["test_family"] not in TABLE_FAMILIES:
        return False
    shape = tuple(sorted((r.get("r") or 2, r.get("k") or 0)))
    return shape in ((2, 2), (2, 3))


ROWS = ALL_ROWS
SMALL = [r for r in ALL_ROWS if small_table(r)]
WITH = [r for r in ROWS if r.get("counts_public") is not False and r["test_family"] != "power"
        and r.get("in_paper") is not False]
SIZE = [r for r in ROWS if r.get("counts_public") is False]
WITH_T = [r for r in WITH if not small_table(r)]  # timing results: without the trivial tables
SIZE_T = [r for r in SIZE if not small_table(r)]
M = {}


def group(r):
    if r["audit"] == "random_pmc":
        return "random"
    return "field" if r["audit"] in FIELD else "targeted"


def ok_time(t, status):
    return t if (status == "ok" and t is not None) else None


# ------------------------------------------------------------ Figure 1: sizes and frontier
def frontier():
    if not FRONT.exists():
        return {}
    out = defaultdict(dict)
    for d in json.load(open(FRONT)):
        out[(d["family"], d["tool"])][json.dumps(d["shape"])] = d
    return out


PANELS = [  # (title, dataset families, bench family, x of a row, x of a bench shape, x label)
    ("Goodness of fit", ["gof_multinomial"], "gof", lambda r: r["k"], lambda s: s, "categories $k$"),
    (r"$2 \times k$ tables, $k \geq 4$", ["contingency_2xk"], "t2k", lambda r: r["k"], lambda s: s, "columns $k$"),
    (r"$r \times c$ tables, $r \geq 3$", ["contingency_rxc"], "rxc",
     lambda r: (r["r"] - 1) * (r["k"] - 1) if r.get("r") else None, lambda s: (s[0] - 1) * (s[1] - 1),
     r"degrees of freedom $(r-1)(c-1)$"),
    ("Rank tests with ties", ["rank_ties"], "ranks", lambda r: r["k"], lambda s: s, "levels $k$"),
    ("KS, two samples", ["ks_discrete"], "ks2", lambda r: r["k"] if (r.get("r") or 1) == 2 else None, lambda s: s, "categories $k$"),
    ("KS, one sample", ["ks_discrete"], "ks1", lambda r: r["k"] if (r.get("r") or 1) == 1 else None, lambda s: s, "categories $k$"),
]


def is_ks(r):
    st = (r.get("exact_stat_used") or "") + (r.get("statistic_name") or "")
    return "KS" in st or st.startswith("D")


def fig_hero():
    fr = frontier()
    fig, axes = plt.subplots(2, 3, figsize=(6.6, 4.3))
    inside = Counter()
    for ax, (title, fams, bf, xr, xs, xl) in zip(axes.flat, PANELS):
        pts = []
        for r in WITH_T + SIZE_T:
            if r["test_family"] not in fams or not r.get("n"):
                continue
            if r["test_family"] == "ks_discrete" and r.get("counts_public") is not False and not is_ks(r):
                continue
            x = xr(r)
            if x is None:
                continue
            pts.append((x, r["n"], r.get("counts_public") is not False))
        pts0 = list(pts)
        import random as _r
        _r.seed(1)
        jit = (lambda x: x * (1 + _r.uniform(-0.06, 0.06))) if bf in ("ks1", "ks2", "gof") else (lambda x: x + _r.uniform(-0.18, 0.18))
        pts = [(jit(x), n, f) for x, n, f in pts]
        for filled in (False, True):
            xs_ = [p[0] for p in pts if p[2] == filled]
            ys_ = [p[1] for p in pts if p[2] == filled]
            ax.scatter(xs_, ys_, s=9, marker="o", lw=0.5, alpha=0.7,
                       facecolors=INK2 if filled else "none", edgecolors=INK2)
        for tool, col, ls in (("ours", OURS, "-"), ("existing", EXIST, "--")):
            d = fr.get((bf, tool), {})
            line = sorted((xs(json.loads(s)), v["max_n"]) for s, v in d.items() if v["max_n"])
            if line:
                ax.plot([a for a, _ in line], [b for _, b in line], ls, color=col, lw=1.4, marker=".", ms=4)
                cap = [xs(json.loads(s)) for s, v in d.items() if v.get("capped")]
                for c in cap:
                    ax.annotate("", xy=(c, max(b for _, b in line) * 2.2), xytext=(c, max(b for _, b in line)),
                                arrowprops=dict(arrowstyle="->", color=col, lw=0.8))
        # classify the published tests of this panel: below both lines, below ours only, above both.
        # A test is below a line if its n is at most the largest n of the first benchmarked shape
        # at or above its own (no shape at or above it: not below).
        lines = {}
        for tool in ("ours", "existing"):
            d = fr.get((bf, tool), {})
            lines[tool] = sorted((xs(json.loads(sh)), v["max_n"] or 0) for sh, v in d.items())
        def below(tool, x, n):
            cand = [b for a, b in lines[tool] if a >= x - 1e-9]
            return bool(cand) and n <= cand[0]
        for x, n, _ in pts0:
            bo, be = below("ours", x, n), below("existing", x, n)
            inside[(bf, "both" if be and bo else "ours_only" if bo else "existing_only" if be else "neither")] += 1
        inside[(bf, "all")] = len(pts0)
        ax.set_yscale("log")
        if bf in ("ks1", "ks2", "gof"):
            ax.set_xscale("log")
            ticks = [2, 3, 5, 10, 20, 50, 100] if bf == "gof" else [3, 5, 10, 20, 50, 100, 300]
            ax.set_xticks(ticks)
            ax.set_xticklabels([str(t) for t in ticks])
            ax.minorticks_off()
        ax.set_title(title, fontsize=8, pad=2)
        ax.set_xlabel(xl, labelpad=1)
        ax.grid(True, color=GRID, lw=0.4)
    for ax in axes[:, 0]:
        ax.set_ylabel("$n$ (observations)")
    handles = [Line2D([], [], color=OURS, lw=1.4, label=f"ours, largest $n$ in {BUDGET} s"),
               Line2D([], [], color=EXIST, lw=1.4, ls="--", label=f"existing exact tool, largest $n$ in {BUDGET} s"),
               Line2D([], [], marker="o", ls="", color=INK2, ms=4, label="published test, counts printed"),
               Line2D([], [], marker="o", ls="", mfc="none", color=INK2, ms=4, label="published test, size only")]
    fig.legend(handles=handles, loc="lower center", ncol=2, frameon=False, bbox_to_anchor=(0.5, -0.01))
    fig.tight_layout(rect=(0, 0.08, 1, 1), h_pad=1.0, w_pad=0.8)
    save(fig, "fig_hero.pdf")
    plt.close(fig)
    for (bf, tool), v in inside.items():
        M[f"inside_{bf}_{tool}"] = v
    for c in ("both", "ours_only", "existing_only", "neither", "all"):
        M[f"hero_{c}"] = sum(v for (bf, t), v in inside.items() if t == c )
    M["hero_both_pct"] = round(100 * M["hero_both"] / M["hero_all"])
    M["hero_ours_only_pct"] = round(100 * M["hero_ours_only"] / M["hero_all"])
    M["hero_neither_pct"] = round(100 * M["hero_neither"] / M["hero_all"])
    # share of the published tests that an exact tool solves in BUDGET seconds: existing tool, our package
    M["hero_existing_pct"] = round(100 * (M["hero_both"] + M.get("hero_existing_only", 0)) / M["hero_all"])
    M["hero_ours_pct"] = round(100 * (M["hero_both"] + M["hero_ours_only"]) / M["hero_all"])


# ------------------------------------------------------------ Figure 4: approximate vs exact p-value
def p_exact(r):
    return r.get("exact_p")


def fig_pvalues():
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(6.6, 2.9))
    rows = [r for r in WITH if p_exact(r) is not None and r.get("approx_p") is not None]
    for r in rows:
        lab, col, mk = FAM[r["test_family"]]
        pe, pa = max(p_exact(r), 1e-300), max(r["approx_p"], 1e-300)
        diff = (pa < 0.05) != (pe < 0.05)
        a1.scatter([pe], [pa], s=10 if diff else 6, marker=mk, facecolors=col if diff else "none",
                   edgecolors=col, lw=0.5, alpha=0.9 if diff else 0.6, zorder=3 if diff else 2)
        if pe >= 1e-40:
            a2.scatter([pe], [min(max(pa / pe, 1e-12), 1e12)], s=6, marker=mk, facecolors="none", edgecolors=col, lw=0.5, alpha=0.6)
    for ax in (a1,):
        ax.set_xscale("log"); ax.set_yscale("log")
        ax.set_xlim(1e-3, 1.5); ax.set_ylim(1e-3, 1.5)
        ax.plot([1e-3, 1.5], [1e-3, 1.5], color=MUTED, lw=0.6)
        ax.axvline(0.05, color=MUTED, lw=0.5, ls=":"); ax.axhline(0.05, color=MUTED, lw=0.5, ls=":")
        ax.fill_between([1e-3, 0.05], 0.05, 1.5, color="#f3b0af", alpha=0.25, lw=0)
        ax.fill_between([0.05, 1.5], 1e-3, 0.05, color="#f3b0af", alpha=0.25, lw=0)
        ax.set_xlabel("exact p-value $p_e$"); ax.set_ylabel("approximate p-value $p_a$")
        ax.set_title("(a) $p_e \\geq 10^{-3}$; shaded: different decisions at 0.05", fontsize=7.5, pad=2)
    a2.set_xscale("log"); a2.set_yscale("log")
    a2.set_xlim(1e-40, 2); a2.set_ylim(3e-13, 3e12)
    a2.axhline(1, color=MUTED, lw=0.6)
    a2.set_xlabel("exact p-value $p_e$"); a2.set_ylabel("$p_a / p_e$")
    a2.set_title("(b) $p_e \\geq 10^{-40}$: size of the error (clipped at $10^{\\pm 12}$)", fontsize=7.5, pad=2)
    handles = [Line2D([], [], marker=m, ls="", mfc="none", color=c, ms=4, label=l)
               for f, (l, c, m) in FAM.items() if any(r["test_family"] == f for r in rows)]
    fig.legend(handles=handles, loc="lower center", ncol=4, frameon=False, bbox_to_anchor=(0.5, -0.02))
    fig.tight_layout(rect=(0, 0.12, 1, 1), w_pad=1.5)
    save(fig, "fig_pvalues.pdf")
    plt.close(fig)


# ------------------------------------------------------------ error of the approximation against the size
def fig_errsize():
    rows = [r for r in WITH if p_exact(r) is not None and r.get("approx_p") is not None and r.get("n")]
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(6.6, 2.7))
    big = [r for r in rows if p_exact(r) >= 1e-3]
    small = [r for r in rows if 0 < p_exact(r) < 1e-3]
    for r in big:
        lab, col, mk = FAM[r["test_family"]]
        a1.scatter([r["n"]], [max(abs(r["approx_p"] - p_exact(r)), 1e-7)], s=5, marker=mk, facecolors="none",
                   edgecolors=col, lw=0.4, alpha=0.6)
    for r in small:
        lab, col, mk = FAM[r["test_family"]]
        a2.scatter([r["n"]], [max(abs(math.log10(max(r["approx_p"], 1e-300) / p_exact(r))), 1e-4)], s=5, marker=mk,
                   facecolors="none", edgecolors=col, lw=0.4, alpha=0.6)

    def med_line(ax, rr, f):
        edges = [10 ** (e / 2) for e in range(1, 15)]
        xs, ys = [], []
        for lo, hi in zip(edges[:-1], edges[1:]):
            v = [f(r) for r in rr if lo <= r["n"] < hi]
            if len(v) >= 8:
                xs.append(math.sqrt(lo * hi)); ys.append(statistics.median(v))
        ax.plot(xs, ys, color=INK, lw=1.0)
        return list(zip(xs, ys))

    M["errsize_big_median"] = med_line(a1, [r for r in big if not is_ks(r)], lambda r: max(abs(r["approx_p"] - p_exact(r)), 1e-7))
    M["errsize_small_median"] = med_line(a2, [r for r in small if not is_ks(r)],
                                         lambda r: max(abs(math.log10(max(r["approx_p"], 1e-300) / p_exact(r))), 1e-4))
    for ax in (a1, a2):
        ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlabel("size of the test $n$")
    a1.set_ylabel(r"$|p_a - p_e|$"); a2.set_ylabel(r"$|\log_{10}(p_a / p_e)|$")
    a1.set_title(r"(a) $p_e \geq 10^{-3}$", fontsize=7.5, pad=2)
    a2.set_title(r"(b) $p_e < 10^{-3}$", fontsize=7.5, pad=2)
    handles = [Line2D([], [], marker=m, ls="", mfc="none", color=c, ms=4, label=l)
               for f, (l, c, m) in FAM.items() if any(r["test_family"] == f for r in rows)]
    handles.append(Line2D([], [], color=INK, lw=1.0, label="median (not KS)"))
    fig.legend(handles=handles, loc="lower center", ncol=4, frameon=False, bbox_to_anchor=(0.5, -0.02))
    fig.tight_layout(rect=(0, 0.13, 1, 1), w_pad=1.5)
    save(fig, "fig_errsize.pdf")
    plt.close(fig)


# ------------------------------------------------------------ X2 ordering against probability ordering
def ordering_pair(r):
    """(exact p of X2, exact p of the probability ordering) for tables and goodness of fit, or None."""
    if r["test_family"] not in ("contingency_2xk", "contingency_rxc", "gof_multinomial"):
        return None
    e = r.get("extra") or {}
    st = r.get("exact_stat_used") or ""
    pe = p_exact(r)
    if pe is None:
        return None
    if st == "chisq" and e.get("exact_p_prob") is not None:
        return pe, e["exact_p_prob"]
    if st == "prob" and e.get("exact_p_chisq") is not None:
        return e["exact_p_chisq"], pe
    return None


def fig_ordering():
    pairs = [(r, ordering_pair(r)) for r in WITH]
    pairs = [(r, p) for r, p in pairs if p and p[0] > 0 and p[1] > 0]
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(6.6, 2.7))
    for r, (pc, pp) in pairs:
        lab, col, mk = FAM[r["test_family"]]
        diff = (pc < 0.05) != (pp < 0.05)
        if pc >= 1e-3 or pp >= 1e-3:
            a1.scatter([pp], [pc], s=9 if diff else 5, marker=mk, facecolors=col if diff else "none", edgecolors=col,
                       lw=0.4, alpha=0.8 if diff else 0.5)
        a2.scatter([r["n"]], [min(max(pc / pp, 1e-6), 1e6)], s=5, marker=mk, facecolors="none", edgecolors=col, lw=0.4,
                   alpha=0.6)
    a1.set_xscale("log"); a1.set_yscale("log"); a1.set_xlim(1e-3, 1.5); a1.set_ylim(1e-3, 1.5)
    a1.plot([1e-3, 1.5], [1e-3, 1.5], color=MUTED, lw=0.6)
    a1.fill_between([1e-3, 0.05], 0.05, 1.5, color="#f3b0af", alpha=0.25, lw=0)
    a1.fill_between([0.05, 1.5], 1e-3, 0.05, color="#f3b0af", alpha=0.25, lw=0)
    a1.set_xlabel("exact p, probability ordering"); a1.set_ylabel(r"exact p, $X^2$ ordering")
    a1.set_title("(a) shaded: different decisions at 0.05", fontsize=7.5, pad=2)
    a2.set_xscale("log"); a2.set_yscale("log"); a2.axhline(1, color=MUTED, lw=0.6)
    a2.set_xlabel("size of the test $n$"); a2.set_ylabel(r"ratio $p_{X^2} / p_{\mathrm{prob}}$")
    a2.set_title("(b) ratio of the two exact p-values (clipped at $10^{\\pm 6}$)", fontsize=7.5, pad=2)
    handles = [Line2D([], [], marker=m, ls="", mfc="none", color=c, ms=4, label=l)
               for f, (l, c, m) in FAM.items() if any(r["test_family"] == f for r, _ in pairs)]
    fig.legend(handles=handles, loc="lower center", ncol=4, frameon=False, bbox_to_anchor=(0.5, -0.02))
    fig.tight_layout(rect=(0, 0.12, 1, 1), w_pad=1.5)
    save(fig, "fig_ordering.pdf")
    plt.close(fig)
    M["ord_tests"] = len(pairs)
    M["ord_papers"] = len({r["doi"] for r, _ in pairs})
    M["ord_diff"] = sum((pc < 0.05) != (pp < 0.05) for _, (pc, pp) in pairs)
    M["ord_diff_papers"] = len({r["doi"] for r, (pc, pp) in pairs if (pc < 0.05) != (pp < 0.05)})
    M["ord_factor_two"] = sum(not (0.5 <= pc / pp <= 2) for _, (pc, pp) in pairs)
    M["ord_factor_two_pct"] = 100 * M["ord_factor_two"] / max(len(pairs), 1)
    big = [(r, p) for r, p in pairs if max(p) >= 1e-3]
    M["ord_big"] = len(big)
    M["ord_big_median_ratio_dev"] = statistics.median(abs(math.log10(pc / pp)) for _, (pc, pp) in big) if big else None


# ------------------------------------------------------------ all sources together (Section 5.3)
def unified():
    rows = [r for r in WITH if p_exact(r) is not None and r.get("approx_p") is not None]
    big = [r for r in rows if p_exact(r) >= 1e-3]
    M["u_big_tests"] = len(big)
    M["u_big_papers"] = len({r["doi"] for r in big})
    M["u_big_change"] = sum(bool(r.get("decision_change")) for r in big)
    M["u_big_change_papers"] = len({r["doi"] for r in big if r.get("decision_change")})
    M["u_big_change_ks"] = sum(bool(r.get("decision_change")) and is_ks(r) for r in big)
    M["u_big_change_notks"] = M["u_big_change"] - M["u_big_change_ks"]
    M["u_big_change_fam"] = dict(Counter(r["test_family"] for r in big if r.get("decision_change")))
    small = [r for r in rows if p_exact(r) < 1e-3]
    M["u_small_tests"] = len(small)
    M["u_small_off10"] = sum(not (0.1 <= max(r["approx_p"], 1e-300) / p_exact(r) <= 10) for r in small if p_exact(r) > 0)
    M["u_small_change"] = sum(bool(r.get("decision_change")) for r in small)
    ks = [r for r in rows if is_ks(r)]
    M["u_ks_tests"] = len(ks)
    M["u_ks_change"] = sum(bool(r.get("decision_change")) for r in ks)
    # existing exact tool failed or wrong, over all sources
    def bad_existing(r):
        s = r.get("existing_exact_status") or ""
        return s.startswith(("timeout", "fail", "inaccurate", "negative", "not valid"))
    bad = [r for r in WITH if bad_existing(r)]
    M["u_exbad"] = len(bad)
    M["u_exbad_ours_ok"] = sum((r.get("exact_status") == "ok") for r in bad)
    M["u_exbad_ours_bound"] = sum((r.get("exact_status") != "ok" and r.get("decision_exact") is not None) for r in bad)
    M["u_exbad_ours_stop"] = M["u_exbad"] - M["u_exbad_ours_ok"] - M["u_exbad_ours_bound"]
    stop = [r for r in WITH if (r.get("exact_status") or "") not in ("ok", "out of scope", "")]
    M["u_stop"] = len(stop)
    M["u_stop_median_n"] = int(statistics.median([r["n"] for r in stop if r.get("n")]))
    M["u_stop_bound"] = sum(r.get("decision_exact") is not None for r in stop)
    # all the tests with counts: share with a decision at the level of the paper (exact p-value or
    # certified bounds); the others: no decision (search stopped, or a statistic that we do not support)
    M["decided"] = sum(r.get("decision_exact") is not None for r in WITH)
    M["decided_total"] = len(WITH)
    M["undecided"] = len(WITH) - M["decided"]
    # one decimal, so that a share below 100% is not printed as 100
    M["decided_pct"] = "100" if not M["undecided"] else f"{100 * M['decided'] / len(WITH):.1f}"
    nk = [r for r in big if not is_ks(r) and r.get("n")]
    for name, lo, hi in (("small", 0, 30), ("mid", 100, 1000), ("large", 1000, 10**12)):
        v = [abs(r["approx_p"] - p_exact(r)) for r in nk if lo <= r["n"] < hi]
        M[f"u_err_{name}"] = round(statistics.median(v), 3)
        M[f"u_change_{name}"] = sum(bool(r.get("decision_change")) for r in nk if lo <= r["n"] < hi)
        M[f"u_tests_{name}"] = len(v)
    M["u_method_approx_pct"] = 100 * sum(r.get("method_reported") in ("asymptotic", "monte_carlo") for r in WITH) / len(WITH)


# ------------------------------------------------------------ Monte Carlo p-values (Section 5.5)
def montecarlo():
    import csv
    mc = [r for r in WITH if r.get("method_reported") == "monte_carlo"]
    M["mc_tests"] = len(mc)
    M["mc_papers"] = len({r["doi"] for r in mc})
    pm = REPO / "data" / "published_tests" / "paper_method.csv"
    rows = list(csv.DictReader(open(pm))) if pm.exists() else []
    M["mc_recomputed"] = len(rows)
    errs = []
    for r in rows:
        try:
            pmc, pe = float(r["mc_paper_p"]), float(r["exact_p"])
        except ValueError:
            continue
        errs.append((pmc, pe, float(r["B_used"])))
        r["_ps"] = float(r["mc_scipy_p"])
    ok = [r for r in rows if r.get("_ps") is not None]
    M["mc_paper_change"] = sum((float(r["mc_paper_p"]) <= 0.05) != (float(r["exact_p"]) <= 0.05) for r in ok)
    M["mc_scipy_change"] = sum((r["_ps"] <= 0.05) != (float(r["exact_p"]) <= 0.05) for r in ok)
    M["mc_max_se"] = max((float(r["mc_paper_se"]) for r in ok), default=None)
    t_ours = {r["id"]: r.get("time_ours_s") for r in WITH}
    timed = [r for r in ok if t_ours.get(r["id"])]
    M["mc_timed"] = len(timed)
    tt = [t_ours[r["id"]] for r in timed]
    M["mc_ours_median_us"] = round(1e6 * statistics.median(tt)) if tt else None
    M["mc_ours_max_s"] = round(max(tt), 1) if tt else None
    M["mc_ours_under1"] = sum(t < 1 for t in tt)
    M["mc_floor_hits"] = sum(pmc <= 1.5 / (B + 1) and pe < pmc for pmc, pe, B in errs)
    M["mc_max_rel_err"] = max((abs(pmc - pe) / pe for pmc, pe, B in errs if pe > 1e-3), default=None)
    M["mc_max_orders"] = round(max((math.log10(pmc / pe) for pmc, pe, B in errs if pe > 0), default=0))


# ------------------------------------------------------------ Figure 5: times on published tests
def fig_times():
    fig, ax = plt.subplots(figsize=(3.4, 3.1))
    lo, hi = 3e-7, 300
    for r in WITH_T:
        te, to = r.get("time_existing_exact_s"), r.get("time_ours_s")
        se, so = r.get("existing_exact_status") or "", r.get("exact_status") or ""
        if se in ("no exact tool", "") or so in ("out of scope", ""):
            continue
        x = to if (so == "ok" and to) else hi * 0.6
        y = te if (se == "ok" and te) else (hi * 0.6 if se.startswith(("timeout", "fail")) else None)
        if y is None:  # wrong value: plotted at its time, in red
            y = te
        if x is None or y is None:
            continue
        lab, col, mk = FAM[r["test_family"]]
        ax.scatter([max(x, lo)], [max(y, lo)], s=7, marker=mk, facecolors="none", edgecolors=col, lw=0.5, alpha=0.7)
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlim(lo, hi); ax.set_ylim(lo, hi)
    ax.plot([lo, hi], [lo, hi], color=MUTED, lw=0.6)
    for v in (INSTANT, LIMIT):
        ax.axvline(v, color=GRID, lw=0.6); ax.axhline(v, color=GRID, lw=0.6)
    # zones: above the diagonal ours is faster; the top band (existing tool stopped or failed) left of the
    # right band holds the tests that only our package solves
    ax.fill_between([lo, LIMIT], LIMIT, hi, color=OURS, alpha=0.08, lw=0)
    ax.text(lo * 2, hi * 0.45, "only our package\nsolves the test", fontsize=6.5, color=INK2, va="top")
    ax.text(lo * 3, LIMIT * 0.05, "our package\nis faster", fontsize=6.5, color=INK2, va="top")
    ax.text(LIMIT * 0.02, lo * 3, "the existing tool\nis faster", fontsize=6.5, color=INK2, ha="right")
    ax.text(hi * 0.5, lo * 30, "our package\nstopped", ha="right", fontsize=6.5, color=INK2)
    ax.set_xlabel("ours (s)"); ax.set_ylabel("existing exact tool (s)")
    fig.tight_layout()
    save(fig, "fig_times.pdf")
    plt.close(fig)


# ------------------------------------------------------------ numbers
def numbers():
    def cls(r, tool):
        if tool == "ours":
            s, t = r.get("exact_status") or "", r.get("time_ours_s")
            if s == "ok":
                return "instant" if t < INSTANT else "slow"
            if s == "out of scope":
                return "none"
            return "bound" if r.get("decision_exact") is not None else "stop"
        s, t = r.get("existing_exact_status") or "", r.get("time_existing_exact_s")
        if s in ("no exact tool", "") or s.startswith("not run"):
            return "none"
        if s.startswith("ok"):
            return "instant" if (t or 0) < INSTANT else "slow"
        if s.startswith(("inaccurate", "negative", "not valid")):
            return "wrong"
        return "fail"

    for g in ("random", "field", "targeted"):
        R = [r for r in WITH if group(r) == g]
        M[f"{g}_tests"] = len(R)
        M[f"{g}_papers"] = len({r["doi"] for r in R})
        for tool in ("ours", "existing"):
            c = Counter(cls(r, tool) for r in R)
            for k, v in c.items():
                M[f"{g}_{tool}_{k}"] = v
        M[f"{g}_approx_change"] = sum(bool(r.get("decision_change")) for r in R)
        rep = [r for r in R if r.get("reported_vs_exact_change") is not None and r.get("decision_reported") is not None]
        M[f"{g}_rep"] = len(rep)
        M[f"{g}_rep_change"] = sum(bool(r["reported_vs_exact_change"]) for r in rep)
        cause = Counter(r.get("decision_change_cause") for r in rep if r["reported_vs_exact_change"])
        for k, v in cause.items():
            M[f"{g}_cause_{k}"] = v
        M[f"{g}_errors"] = sum(r.get("reporting_error") is True for r in R)
        M[f"{g}_error_papers"] = len({r["doi"] for r in R if r.get("reporting_error") is True})
        bad = [r for r in R if cls(r, "existing") in ("fail", "wrong")]
        M[f"{g}_exbad"] = len(bad)
        M[f"{g}_exbad_ours_ok"] = sum(cls(r, "ours") in ("instant", "slow") for r in bad)
        M[f"{g}_exbad_ours_bound"] = sum(cls(r, "ours") == "bound" for r in bad)
        M[f"{g}_exbad_ours_stop"] = sum(cls(r, "ours") == "stop" for r in bad)
        by = Counter(r["test_family"] for r in R)
        for f, v in by.items():
            M[f"{g}_fam_{f}"] = v
        M[f"{g}_fam_change"] = dict(Counter(r["test_family"] for r in R if r.get("decision_change")))
    both = [r for r in WITH_T if r.get("exact_status") == "ok" and (r.get("existing_exact_status") or "").startswith("ok")
            and r.get("time_ours_s") and r.get("time_existing_exact_s")]
    # share of the published tests with counts that each tool solves in BUDGET s, on the observation itself
    obs = [r for r in WITH_T if (r.get("exact_status") or "") != "out of scope"]
    def solved(r, tool):
        if tool == "ours":
            return r.get("exact_status") == "ok" and (r.get("time_ours_s") or 1e9) < BUDGET
        st = r.get("existing_exact_status") or ""
        return st.startswith("ok") and (r.get("time_existing_exact_s") or 1e9) < BUDGET
    M["obs_all"] = len(obs)
    M["obs_existing"] = sum(solved(r, "existing") for r in obs)
    M["obs_ours"] = sum(solved(r, "ours") for r in obs)
    M["obs_existing_pct"] = round(100 * M["obs_existing"] / len(obs))
    M["obs_ours_pct"] = round(100 * M["obs_ours"] / len(obs))
    M["speed_rows"] = len(both)
    M["speed_median"] = statistics.median(r["time_existing_exact_s"] / r["time_ours_s"] for r in both) if both else None
    small = [r for r in WITH if p_exact(r) is not None and 0 < p_exact(r) < 1e-6 and r.get("approx_p")
             and r["test_family"] not in ("ks_discrete", "maxz_box")]
    M["smallp"] = len(small)
    M["smallp_off10"] = sum(not (0.1 <= r["approx_p"] / p_exact(r) <= 10) for r in small)
    M["smallp_maxorders"] = max((abs(math.log10(max(r["approx_p"], 1e-300) / p_exact(r))) for r in small), default=None)
    M["sizes"] = len(SIZE)
    M["size_papers"] = len({r["doi"] for r in SIZE})
    M["small_rows"] = len(SMALL)
    M["small_papers"] = len({r["doi"] for r in SMALL})
    M["small_only_papers"] = len({r["doi"] for r in SMALL} - {r["doi"] for r in ROWS})
    M["small_twobytwo"] = sum(tuple(sorted((r.get("r") or 2, r.get("k") or 0))) == (2, 2) for r in SMALL)
    M["small_twobythree"] = len(SMALL) - M["small_twobytwo"]
    M["total_rows"] = len(ALL_ROWS)
    M["total_papers"] = len({r["doi"] for r in ALL_ROWS})
    M["all_rows"] = len(ROWS)
    M["all_papers"] = len({r["doi"] for r in ROWS})
    M["with_rows"] = len([r for r in ROWS if r.get("counts_public") is not False])
    M["with_papers"] = len({r["doi"] for r in ROWS if r.get("counts_public") is not False})
    json.dump(M, open(GEN / "review_numbers.json", "w"), indent=1, default=str)
    names = {"1": "One", "2": "Two", "0": "Zero"}
    out = []
    for k, v in M.items():
        if isinstance(v, dict) or v is None:
            continue
        name = "Rv" + "".join(names.get(w, w.capitalize()) for w in k.replace("2x2", "twobytwo").replace("2xk", "twobyk").split("_"))
        digits = dict(zip("0123456789", ["Zero", "One", "Two", "Three", "Four", "Five", "Six", "Seven", "Eight", "Nine"]))
        name = "".join(digits.get(ch, ch) for ch in name if ch.isalnum())
        val = f"{v:.0f}" if isinstance(v, float) and v >= 10 else (f"{v:.2g}" if isinstance(v, float) else v)
        out.append(f"\\newcommand{{\\{name}}}{{{val}}}")
    (GEN / "numbers_review.tex").write_text("\n".join(out) + "\n")


# ------------------------------------------------------------ the random sample (Section 5.1)
PAPERS = REPO / "data" / "published_tests" / "protocol" / "random_pmc" / "papers.csv"


def wilson(k, n, z=1.96):
    """95% Wilson interval of a proportion k / n, in percent."""
    if not n:
        return (None, None)
    p = k / n
    c = (p + z * z / (2 * n)) / (1 + z * z / n)
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n)
    return (100 * (c - h), 100 * (c + h))


def random_sample():
    import csv
    P = list(csv.DictReader(open(PAPERS)))
    st = Counter(p["status"] for p in P)
    M["rs_drawn"] = len(P)
    research = [p for p in P if p["status"] not in ("not_research", "no_full_text")]
    oncounts = [p for p in research if p["status"] in ("counts", "no_counts", "counts_no_result")]
    printed = [p for p in oncounts if p["status"] in ("counts", "counts_no_result")]
    M["rs_research"] = len(research)
    M["rs_oncounts"] = len(oncounts)
    M["rs_printed"] = len(printed)
    M["rs_notcounts"] = st["not_counts"]
    M["rs_oncounts_pct"] = 100 * len(oncounts) / len(research)
    M["rs_printed_pct"] = 100 * len(printed) / len(oncounts)
    M["rs_printed_lo"], M["rs_printed_hi"] = wilson(len(printed), len(oncounts))
    R = [r for r in WITH if r["audit"] == "random_pmc"]
    by = defaultdict(list)
    for r in R:
        by[r["doi"]].append(r)
    M["rs_tests"], M["rs_test_papers"] = len(R), len(by)
    meth = Counter(r.get("method_reported") or "unspecified" for r in R)
    for k in ("asymptotic", "exact", "monte_carlo", "unspecified"):
        M[f"rs_method_{k}_pct"] = 100 * meth[k] / len(R)
    # the same shares with each paper weighted 1 (a paper with many tests does not dominate)
    for k in ("asymptotic", "exact", "monte_carlo", "unspecified"):
        M[f"rs_method_{k}_paper_pct"] = 100 * sum(
            sum((r.get("method_reported") or "unspecified") == k for r in rs) / len(rs) for rs in by.values()) / len(by)
    # per paper: at least one test whose decision at alpha differs (approximate vs exact), or with a reporting error
    def per_paper(name, pred):
        k = sum(any(pred(r) for r in rs) for rs in by.values())
        M[f"rs_{name}_tests"] = sum(bool(pred(r)) for r in R)
        M[f"rs_{name}_papers"] = k
        M[f"rs_{name}_pct"] = 100 * k / len(by)
        M[f"rs_{name}_lo"], M[f"rs_{name}_hi"] = wilson(k, len(by))
    per_paper("approx", lambda r: r.get("decision_change"))
    per_paper("error", lambda r: r.get("reporting_error"))
    per_paper("repchange", lambda r: r.get("reported_vs_exact_change"))
    # the printed decision of the paper differs from the exact one because of the approximation, and
    # among these: a significant result in the paper that the exact p-value does not support
    per_paper("revapprox", lambda r: r.get("decision_change_cause") == "approximation")
    per_paper("revsig", lambda r: r.get("decision_change_cause") == "approximation"
              and r.get("decision_reported") is True and r.get("decision_exact") is False)
    ch = [r for r in R if r.get("decision_change")]
    M["rs_approx_sig_to_ns"] = sum(r.get("decision_at_reported_alpha_approx") is True and r.get("decision_exact") is False
                                   for r in ch)
    M["rs_approx_ns_to_sig"] = sum(r.get("decision_at_reported_alpha_approx") is False and r.get("decision_exact") is True
                                   for r in ch)
    M["rs_approx_small_tables"] = sum(r["test_family"] == "contingency_2xk" and r.get("k") in (2, 3) for r in ch)
    per_paper("slow", lambda r: (r.get("time_existing_exact_s") or 0) > 10 or not (r.get("existing_exact_status") or "ok").startswith("ok"))
    M["rs_ours_max_s"] = max((r.get("time_ours_s") or 0) for r in R)
    M["rs_ours_over1"] = sum((r.get("time_ours_s") or 0) > 1 for r in R)
    M["rs_cause"] = dict(Counter(r.get("decision_change_cause") for r in R if r.get("reported_vs_exact_change")))
    M["rs_fam"] = dict(Counter(r["test_family"] for r in R))


# ------------------------------------------------------------ rates of the random sample over time
PERIODS = [(2006, 2015), (2016, 2020), (2021, 2022), (2023, 2024), (2025, 2026)]


def logistic_slope(xs, ys):
    """Logistic regression of ys (0/1) on xs by Newton steps: slope, its standard error, two-sided p (Wald)."""
    import numpy as np
    from scipy.stats import norm
    X = np.column_stack([np.ones(len(xs)), np.asarray(xs, float)])
    y = np.asarray(ys, float)
    b = np.zeros(2)
    for _ in range(50):
        mu = 1 / (1 + np.exp(-X @ b))
        H = X.T @ (X * (mu * (1 - mu))[:, None])
        step = np.linalg.solve(H, X.T @ (y - mu))
        b += step
        if abs(step).max() < 1e-10:
            break
    se = math.sqrt(np.linalg.inv(H)[1, 1])
    return b[1], se, 2 * norm.sf(abs(b[1] / se))


def trend():
    R = [r for r in WITH if r["audit"] == "random_pmc"]
    by = defaultdict(list)
    for r in R:
        by[r["doi"]].append(r)
    papers = [(int(v[0]["year"]), any(r.get("reporting_error") for r in v), any(r.get("decision_change") for r in v))
              for v in by.values() if v[0].get("year")]
    fig, ax = plt.subplots(figsize=(3.6, 2.4))
    for j, (name, col, mk, lab) in enumerate((("error", OURS, "o", "reporting error"),
                                               ("approx", EXIST, "s", "approximation changes the decision"))):
        ix = 1 if name == "error" else 2
        xs, ys, lo, hi = [], [], [], []
        for a, b in PERIODS:
            sel = [p for p in papers if a <= p[0] <= b]
            k = sum(p[ix] for p in sel)
            l, h = wilson(k, len(sel))
            M[f"trend_{name}_{a}_pct"] = 100 * k / len(sel)
            M[f"trend_{name}_{a}_n"] = len(sel)
            xs.append(PERIODS.index((a, b)) + (j - 0.5) * 0.12); ys.append(100 * k / len(sel)); lo.append(l); hi.append(h)
        ax.errorbar(xs, ys, yerr=[[y - l for y, l in zip(ys, lo)], [h - y for y, h in zip(ys, hi)]],
                    fmt=mk + "-", color=col, ms=3.5, lw=1, capsize=2, label=lab)
        slope, se, pv = logistic_slope([p[0] for p in papers], [p[ix] for p in papers])
        M[f"trend_{name}_or10"] = math.exp(10 * slope)  # odds ratio per 10 years
        M[f"trend_{name}_p"] = pv
    ax.set_xticks(range(len(PERIODS)))
    ax.set_xticklabels([f"{a}\u2013{str(b)[2:]}" for a, b in PERIODS], fontsize=6.5)
    ax.set_ylabel("papers (%)")
    ax.set_ylim(0, 75)
    ax.grid(True, axis="y", color=GRID, lw=0.4)
    ax.set_xlabel("year of the paper")
    ax.legend(frameon=False, fontsize=6.5, loc="upper center", ncol=1)
    fig.tight_layout()
    save(fig, "fig_trend.pdf")
    plt.close(fig)


if __name__ == "__main__":
    random_sample()
    trend()
    fig_hero()
    fig_pvalues()
    fig_times()
    fig_errsize()
    fig_ordering()
    unified()
    montecarlo()
    numbers()
    print(json.dumps({k: v for k, v in M.items()}, default=str)[:3000])
