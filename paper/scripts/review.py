#!/usr/bin/env python3
"""Section 5 (published tests on counts) and Figure 1: all tests together.

Reads data/published_tests/published_tests.json and
experiments/bench/results/frontier_max_n_10s.json; writes
  figures/fig_hero.pdf        published test sizes against the 10-s frontier of each tool
  figures/fig_outcomes.pdf    per test: which tool gives the exact p-value, and what it changes
  figures/fig_times.pdf       time of the existing exact tool against ours, on published tests
  figures/fig_pvalues.pdf     approximate against exact p-value, and their ratio
  figures/fig_errsize.pdf     error of the approximation against the size of the test
  figures/fig_ordering.pdf    exact p-values of X2 and of the probability ordering
  figures/fig_trend.pdf       rates of the random sample over time
  generated/table_twoway.tex  speed of the exact tools against the effect of the exact p-value
  generated/table_bounds.tex  the bound that decides each test without an exact p-value
  generated/numbers_review.tex, generated/review_numbers.json

Order of the tests, everywhere: multinomial test, 2 x k table, r x c table, ordered categories,
Mann-Whitney with ties, Barnard and Boschloo. The 2 x k tables are 86% of the tests with counts, so the
scatter figures show them as a density in their own panel.
"""
import json
import math
import re
import statistics
from collections import Counter, defaultdict
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap, LogNorm  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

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
FAM = {  # dataset family -> (label, color, marker), in the order of the paper
    "gof_multinomial": ("multinomial test", "#2a78d6", "o"),
    "contingency_2xk": (r"$2 \times k$ table", "#1baf7a", "s"),
    "contingency_rxc": (r"$r \times c$ table", "#b844a8", "P"),
    "ks_discrete": ("ordered categories", "#e34948", "v"),
    "rank_ties": ("Mann-Whitney, ties", "#eda100", "^"),
    "unconditional_2x2": ("Barnard, Boschloo", "#52514e", "X"),
    "maxz_box": (r"largest $|z|$", "#898781", "D"),
}
FIGW = 6.26  # inches: the text width of the paper, so that the font sizes below are the printed ones
DENSITY = LinearSegmentedColormap.from_list("density", ["#d3f0e3", "#7fd3b1", "#1baf7a", "#0d6b49", "#04301f"])
# panels of the scatter figures: the 2 x k tables alone (density), then the other tests (one mark per test)
GROUPS = [(r"$2 \times k$ tables", ("contingency_2xk",)),
          (r"multinomial, $r \times c$ tables", ("gof_multinomial", "contingency_rxc")),
          ("the other tests", ("ks_discrete", "rank_ties", "unconditional_2x2", "maxz_box"))]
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


# 3 rows are tests that we added on the table of a paper (in_paper = false): they are not published tests
ALL_ROWS = [r for r in json.load(open(DATA))["rows"] if r.get("in_paper") is not False]
TABLE_FAMILIES = ("contingency_2xk", "contingency_rxc", "unconditional_2x2")
SMALL_FAMILIES = ("contingency_2xk", "contingency_rxc")  # not Barnard and Boschloo: they have no explicit formula


def small_table(r):
    """2 x 2, 2 x 3 and 3 x 2 tables: left out of the timing results only (trivial cases, explicit formula)."""
    if r["test_family"] not in SMALL_FAMILIES:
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
    ("Multinomial test", ["gof_multinomial"], "gof", lambda r: r["k"], lambda s: s, "categories $k$"),
    (r"$2 \times k$ table, $k \geq 4$", ["contingency_2xk"], "t2k", lambda r: max(r.get("r") or 2, r["k"]) if r.get("k") else None,
     lambda s: s, "columns $k$"),
    (r"$r \times c$ table, $r \geq 3$", ["contingency_rxc"], "rxc",
     lambda r: (r["r"] - 1) * (r["k"] - 1) if r.get("r") else None, lambda s: (s[0] - 1) * (s[1] - 1),
     r"degrees of freedom $(r-1)(c-1)$"),
    ("KS, multinomial", ["ks_discrete"], "ks1", lambda r: r["k"] if (r.get("r") or 1) == 1 else None, lambda s: s, "categories $k$"),
    (r"KS, $2 \times k$ table", ["ks_discrete"], "ks2", lambda r: r["k"] if (r.get("r") or 1) == 2 else None, lambda s: s, "categories $k$"),
    ("Mann-Whitney, ties", ["rank_ties"], "ranks", lambda r: r["k"], lambda s: s, "levels $k$"),
]


def is_ks(r):
    st = (r.get("exact_stat_used") or "") + (r.get("statistic_name") or "")
    return "KS" in st or st.startswith("D")


def fig_hero():
    fr = frontier()
    fig, axes = plt.subplots(2, 3, figsize=(FIGW, 4.2))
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
        pts = [(jit(x), n, f) for x, n, f in pts if bf != "t2k" or x >= 4]  # 3 rows of other shapes: in the counts only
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
        ax.set_axisbelow(True)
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
    # share of the published tests that an exact tool solves in BUDGET seconds: existing tool, ours
    M["hero_existing_pct"] = round(100 * (M["hero_both"] + M.get("hero_existing_only", 0)) / M["hero_all"])
    M["hero_ours_pct"] = round(100 * (M["hero_both"] + M["hero_ours_only"]) / M["hero_all"])


# ------------------------------------------------------------ Figure 4: approximate vs exact p-value
def p_exact(r):
    return r.get("exact_p")


def density(ax, x, y, extent, gridsize=(34, 22)):
    """Number of tests per hexagon (log axes; extent in log10), light to dark."""
    ax.set_xscale("log"); ax.set_yscale("log")
    return ax.hexbin(x, y, xscale="log", yscale="log", gridsize=gridsize, extent=extent, mincnt=1,
                     cmap=DENSITY, norm=LogNorm(1, 1000), lw=0.1, zorder=2)


def marks(ax, rows, xf, yf, filled=lambda r: False, s=8):
    """One mark per test: hollow, or filled if filled(r); one scatter call per family."""
    for f, (_, col, mk) in FAM.items():
        for full in (False, True):
            R = [r for r in rows if r["test_family"] == f and bool(filled(r)) == full]
            if R:
                ax.scatter([xf(r) for r in R], [yf(r) for r in R], s=s * (1.5 if full else 1), marker=mk,
                           facecolors=col if full else "none", edgecolors="white" if full else col,
                           lw=0.3 if full else 0.5, alpha=1.0 if full else 0.7, zorder=4 if full else 3)


def dots(ax, rows, xf, yf):
    """Black dots on a density: the few tests with a different decision."""
    ax.scatter([xf(r) for r in rows], [yf(r) for r in rows], s=5, color=INK, edgecolors="white", lw=0.25, zorder=5)


def fam_handles(fams, filled=None):
    h = [Line2D([], [], marker=FAM[f][2], ls="", mfc="none", color=FAM[f][1], ms=4, label=FAM[f][0])
         for f in FAM if f in fams and f != "contingency_2xk"]
    if filled:
        h.append(Line2D([], [], marker="o", ls="", color=INK, ms=3.2, label=filled))
    return h


def foot(fig, hb, handles, ncol, y=0.0, left=0.09, text=r"$2 \times k$ tables per cell"):
    """Below the panels: the color scale of the density at the left, the legend of the marks at the right."""
    cax = fig.add_axes([left, y + 0.055, 0.17, 0.016])
    cb = fig.colorbar(hb, cax=cax, orientation="horizontal", ticks=[1, 10, 100, 1000])
    cb.ax.set_xticklabels(["1", "10", "100", "1000"])
    cb.ax.tick_params(length=2, pad=1, labelsize=7)
    cb.ax.minorticks_off()
    cb.outline.set_visible(False)
    cax.set_title(text, fontsize=7, pad=2)
    fig.legend(handles=handles, loc="lower right", ncol=ncol, frameon=False, bbox_to_anchor=(1.0, y),
               columnspacing=1.2, handletextpad=0.3, labelspacing=0.35)


def letters(axes):
    for ax, c in zip(axes.flat, "abcdef"):
        ax.text(0.03, 0.97, f"({c})", transform=ax.transAxes, fontsize=7.5, va="top", ha="left", zorder=6,
                bbox=dict(fc="white", ec="none", alpha=0.8, pad=0.8))


def decision_areas(ax):
    ax.plot([1e-3, 1.5], [1e-3, 1.5], color=MUTED, lw=0.6, zorder=2.5)
    ax.fill_between([1e-3, 0.05], 0.05, 1.5, color="#f3b0af", alpha=0.3, lw=0, zorder=0)
    ax.fill_between([0.05, 1.5], 1e-3, 0.05, color="#f3b0af", alpha=0.3, lw=0, zorder=0)
    ax.set_xlim(1e-3, 1.5); ax.set_ylim(1e-3, 1.5)


def fig_pvalues():
    rows = [r for r in WITH if p_exact(r) is not None and r.get("approx_p") is not None]
    pe = lambda r: max(p_exact(r), 1e-300)
    pa = lambda r: max(r["approx_p"], 1e-300)
    diff = lambda r: (pa(r) < 0.05) != (pe(r) < 0.05)
    ratio = lambda r: min(max(pa(r) / pe(r), 1e-12), 1e12)
    fig, axes = plt.subplots(2, 3, figsize=(FIGW, 4.5), sharey="row")
    for j, (title, fams) in enumerate(GROUPS):
        G = [r for r in rows if r["test_family"] in fams]
        big = [r for r in G if pe(r) >= 1e-3]
        small = [r for r in G if 1e-40 <= pe(r) < 1e-3]
        a1, a2 = axes[:, j]
        clip = lambda r: max(pa(r), 1.05e-3)  # p_a below the panel: on its lower edge
        if j == 0:
            hb = density(a1, [pe(r) for r in big], [clip(r) for r in big], (-3, 0.18, -3, 0.18))
            dots(a1, [r for r in big if diff(r)], pe, clip)
            density(a2, [pe(r) for r in small], [ratio(r) for r in small], (-40, -3, -12, 12))
        else:
            marks(a1, big, pe, clip, filled=diff)
            marks(a2, small, pe, ratio)
        for ax in (a1, a2):
            ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlabel("exact p-value $p_e$", labelpad=1)
        decision_areas(a1)
        a1.set_title(title, fontsize=8, pad=3)
        a2.axhline(1, color=MUTED, lw=0.6, zorder=2.5)
        a2.set_xlim(1e-40, 1e-3); a2.set_ylim(2e-13, 5e12)
        a2.set_xticks([1e-40, 1e-30, 1e-20, 1e-10, 1e-3]); a2.set_yticks([1e-12, 1e-6, 1, 1e6, 1e12])
        a2.minorticks_off()
        M[f"pv_below_{'abc'[j]}"] = sum(0 < p_exact(r) < 1e-40 for r in G)  # not in the second row of panels
    axes[0, 0].set_ylabel("approximate p-value $p_a$"); axes[1, 0].set_ylabel("$p_a / p_e$")
    letters(axes)
    fig.tight_layout(rect=(0, 0.11, 1, 1), w_pad=0.6, h_pad=1.0)
    foot(fig, hb, fam_handles({r["test_family"] for r in rows}, "filled: different decision at 0.05"), 3)
    save(fig, "fig_pvalues.pdf")
    plt.close(fig)


# ------------------------------------------------------------ error of the approximation against the size
def fig_errsize():
    rows = [r for r in WITH if p_exact(r) is not None and r.get("approx_p") is not None and r.get("n")]
    big = [r for r in rows if p_exact(r) >= 1e-3]
    small = [r for r in rows if 0 < p_exact(r) < 1e-3]
    err = lambda r: max(abs(r["approx_p"] - p_exact(r)), 1e-7)
    rel = lambda r: max(abs(math.log10(max(r["approx_p"], 1e-300) / p_exact(r))), 1e-4)

    def med(rr, f):  # median in bins of half a power of 10 with at least 8 tests
        edges = [10 ** (e / 2) for e in range(1, 15)]
        out = []
        for lo, hi in zip(edges[:-1], edges[1:]):
            v = [f(r) for r in rr if lo <= r["n"] < hi]
            if len(v) >= 8:
                out.append((math.sqrt(lo * hi), statistics.median(v)))
        return out

    M["errsize_big_median"] = med([r for r in big if not is_ks(r)], err)
    M["errsize_small_median"] = med([r for r in small if not is_ks(r)], rel)
    fig, axes = plt.subplots(2, 3, figsize=(FIGW, 4.3), sharex=True, sharey="row")
    floor = (1e-5, 1e-3)  # smaller errors: on the lower edge of the panel
    for i, (R, f, ymax) in enumerate(((big, err, 1.5), (small, rel, 600))):
        g = lambda r, f=f, lo=floor[i]: max(f(r), 1.15 * lo)
        for j, (_, fams) in enumerate(GROUPS):
            ax = axes[i, j]
            G = [r for r in R if r["test_family"] in fams]
            if j == 0:
                hb = density(ax, [r["n"] for r in G], [g(r) for r in G],
                             (0.5, 8.2, math.log10(floor[i]), math.log10(ymax)))
            else:
                marks(ax, G, lambda r: r["n"], g)
            # medians: one line for the panels 1 and 2; in the panel 3, the ordered categories behave differently
            sets = [G] if j < 2 else [[r for r in G if r["test_family"] == "ks_discrete"],
                                      [r for r in G if r["test_family"] == "rank_ties"]]
            for S in sets:
                m = med(S, f)
                if len(m) >= 2:
                    col = INK if j < 2 else {"ks_discrete": "#9c1f1e", "rank_ties": "#8a5d00"}[S[0]["test_family"]]
                    ax.plot([a for a, _ in m], [b for _, b in m], color="white", lw=2.6, zorder=5)
                    ax.plot([a for a, _ in m], [b for _, b in m], color=col, lw=1.3, zorder=6)
            ax.set_xscale("log"); ax.set_yscale("log")
            ax.set_xlim(3, 2e8); ax.set_ylim(floor[i], ymax)
            ax.set_xticks([1e1, 1e3, 1e5, 1e7]); ax.minorticks_off()
            ax.grid(True, color=GRID, lw=0.4, zorder=0)
    for ax, (title, _) in zip(axes[0], GROUPS):
        ax.set_title(title, fontsize=8, pad=3)
    for ax in axes[1]:
        ax.set_xlabel("size of the test $n$", labelpad=1)
    axes[0, 0].set_ylabel(r"$|p_a - p_e|$, for $p_e \geq 10^{-3}$")
    axes[1, 0].set_ylabel(r"$|\log_{10}(p_a / p_e)|$, for $p_e < 10^{-3}$")
    letters(axes)
    fig.tight_layout(rect=(0, 0.11, 1, 1), w_pad=0.6, h_pad=0.8)
    foot(fig, hb, fam_handles({r["test_family"] for r in rows}) + [Line2D([], [], color=INK, lw=1.3, label="median")], 3)
    save(fig, "fig_errsize.pdf")
    plt.close(fig)


# ------------------------------------------------------------ X2 ordering against probability ordering
def ordering_pair(r):
    """(exact p of X2, exact p of the probability ordering) for tables and the multinomial test, or None."""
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
    P = {id(r): p for r, p in pairs}
    pc, pp = (lambda r: P[id(r)][0]), (lambda r: P[id(r)][1])
    diff = lambda r: (pc(r) < 0.05) != (pp(r) < 0.05)
    edge = lambda f: (lambda r: max(f(r), 1.05e-3))
    ratio = lambda r: min(max(pc(r) / pp(r), 1e-6), 1e6)
    fig, axes = plt.subplots(2, 3, figsize=(FIGW, 4.5), sharey="row")
    for j, (title, fam) in enumerate((("multinomial test", "gof_multinomial"), (r"$2 \times k$ tables", "contingency_2xk"),
                                      (r"$r \times c$ tables", "contingency_rxc"))):
        G = [r for r, _ in pairs if r["test_family"] == fam]
        big = [r for r in G if max(P[id(r)]) >= 1e-3]
        a1, a2 = axes[:, j]
        if fam == "contingency_2xk":
            hb = density(a1, [edge(pp)(r) for r in big], [edge(pc)(r) for r in big], (-3, 0.18, -3, 0.18))
            dots(a1, [r for r in big if diff(r)], pp, pc)
            density(a2, [r["n"] for r in G], [ratio(r) for r in G], (0.5, 8.2, -2.7, 6.2))
        else:
            marks(a1, big, edge(pp), edge(pc), filled=diff)
            marks(a2, G, lambda r: r["n"], ratio)
        for ax in (a1, a2):
            ax.set_xscale("log"); ax.set_yscale("log")
        decision_areas(a1)
        a1.set_title(title, fontsize=8, pad=3)
        a1.set_xlabel("exact p, probability ordering", labelpad=1)
        a2.axhline(1, color=MUTED, lw=0.6, zorder=2.5)
        a2.set_xlim(3, 2e8); a2.set_ylim(2e-3, 3e6)
        a2.set_xticks([1e1, 1e3, 1e5, 1e7]); a2.set_yticks([1e-2, 1, 1e2, 1e4, 1e6]); a2.minorticks_off()
        a2.set_xlabel("size of the test $n$", labelpad=1)
    axes[0, 0].set_ylabel(r"exact p, $X^2$ ordering"); axes[1, 0].set_ylabel(r"$p_{X^2} / p_{\mathrm{prob}}$")
    letters(axes)
    fig.tight_layout(rect=(0, 0.11, 1, 1), w_pad=0.6, h_pad=1.0)
    foot(fig, hb, fam_handles({"gof_multinomial", "contingency_rxc"}, "filled: different decision at 0.05"), 3, y=0.0)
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


# ------------------------------------------------------------ what the two exact tools give (Figures 6 and 7)
def existing_ok(r):
    """The existing exact tool gives a p-value that agrees with ours (relative error below 1e-3)."""
    return (r.get("existing_exact_status") or "").startswith("ok") and r.get("time_existing_exact_s") is not None


def one_column(r):
    return r["test_family"] == "contingency_2xk" and r.get("k") == 1


def tool_class(r):
    """Which tool gives the exact p-value of a published test with counts.

    existing: the existing exact tool gives a correct p-value in less than BUDGET s (then ours does too);
    exact: only ours gives the exact p-value (existing tool: BUDGET s or more, stopped at 60 s, failed, wrong value,
    no tool, or n too large to run it); bound: no tool gives the exact p-value, our certified bounds give the decision;
    nocomp: no comparison, ours gives the exact p-value: KS tests where the paper prints only D and n, so that the
    existing tool was not run, and 2 x 1 tables (an empty column: p = 1, and fisher.test stops with an error)."""
    if r.get("exact_status") != "ok":
        return "bound"
    if (r.get("existing_exact_status") or "").startswith("not run (needs") or one_column(r):
        return "nocomp"
    return "existing" if existing_ok(r) and r["time_existing_exact_s"] < BUDGET else "exact"


def approx_class(r):
    """Effect of the exact p-value: diff (different decision at the level of the paper), else near / far (p_a within /
    not within a factor 2 of p_e), else unknown (only bounds [p-, p+], and they do not tell near from far).
    P-values below 1e-300 count as 1e-300."""
    if r.get("decision_change"):
        return "diff"
    pa = max(r["approx_p"], 1e-300)
    if p_exact(r) is not None:
        lo = hi = max(p_exact(r), 1e-300)
    else:
        b = (r.get("extra") or {}).get("bounds") or [0.0, 1.0]
        lo, hi = max(b[0], 1e-300), max(min(b[1], r["bound_p"]), 1e-300)
    if hi <= 2 * pa and pa <= 2 * lo:
        return "near"
    return "far" if pa > 2 * hi or 2 * pa < lo else "unknown"


def speed_class(r):
    """Rows of the two-way table."""
    c = tool_class(r)
    if c != "existing":
        return c
    x = r["time_existing_exact_s"] / r["time_ours_s"]
    return "ten" if x >= 10 else "two" if x >= 2 else "same"


def fig_times():
    import random
    rng = random.Random(1)
    lo, hi, band = 5e-7, 1.5e3, 90.0
    jitter = lambda: 10 ** rng.uniform(math.log10(band * 1.35), math.log10(hi / 1.35))
    fig, axes = plt.subplots(1, 3, figsize=(FIGW, 2.75), sharey=True)
    for j, (title, fams) in enumerate(GROUPS):
        ax = axes[j]
        G = [r for r in WITH_T if r["test_family"] in fams and tool_class(r) != "nocomp"]
        x = {id(r): max(r["time_ours_s"], lo) if r["exact_status"] == "ok" else jitter() for r in G}
        y = {id(r): max(r["time_existing_exact_s"], lo) if existing_ok(r) else jitter() for r in G}
        fx, fy = (lambda r: x[id(r)]), (lambda r: y[id(r)])
        ax.fill_between([lo, hi], band, hi, color=OURS, alpha=0.10, lw=0, zorder=0)
        ax.fill_between([band, hi], lo, hi, color=MUTED, alpha=0.18, lw=0, zorder=0)
        if j == 0:
            both = [r for r in G if existing_ok(r)]
            hb = density(ax, [fx(r) for r in both], [fy(r) for r in both],
                         (math.log10(lo), math.log10(hi), math.log10(lo), math.log10(hi)), gridsize=(38, 24))
            G = [r for r in G if not existing_ok(r)]
        marks(ax, G, fx, fy, s=7)
        ax.set_xscale("log"); ax.set_yscale("log")
        ax.plot([lo, band], [lo, band], color=MUTED, lw=0.7, zorder=2.5)
        ax.set_xlim(lo, hi); ax.set_ylim(lo, hi)
        ticks = [1e-6, 1e-4, 1e-2, 1]
        ax.set_xticks(ticks); ax.set_yticks(ticks); ax.minorticks_off()
        ax.set_title(title + (r", $k \geq 4$" if j == 0 else ""), fontsize=8, pad=3)
        ax.set_xlabel("ours (s)", labelpad=1)
        ax.grid(True, color=GRID, lw=0.4, zorder=0)
    axes[0].set_ylabel("existing exact tool (s)")
    kw = dict(fontsize=7, color=INK2, zorder=7)
    axes[0].text(lo * 1.6, band * 0.7, "$\\uparrow$ no correct\np-value", va="top", **kw)
    axes[0].text(math.sqrt(band * hi), lo * 2, "only bounds", va="bottom", ha="center", rotation=90, **kw)
    axes[0].text(lo * 3, 0.02, "ours is\nfaster", va="center", **kw)
    axes[0].text(band * 0.5, lo * 4, "existing tool\nis faster", va="center", ha="right", **kw)
    fig.tight_layout(rect=(0, 0.17, 1, 1), w_pad=0.6)
    foot(fig, hb, fam_handles({r["test_family"] for r in WITH_T}), 3, y=0.03)
    save(fig, "fig_times.pdf")
    plt.close(fig)


OUT_TESTS = [  # (key, label, predicate), in the order of the paper
    ("gof", "Multinomial test", lambda r: r["test_family"] == "gof_multinomial"),
    ("small", r"$2 \times 2$, $2 \times 3$ tables", lambda r: r["test_family"] != "unconditional_2x2" and (small_table(r) or one_column(r))),
    ("t2k", r"$2 \times k$ table, $k \geq 4$", lambda r: r["test_family"] == "contingency_2xk" and not (small_table(r) or one_column(r))),
    ("rxc", r"$r \times c$ table, $r \geq 3$", lambda r: r["test_family"] == "contingency_rxc" and not small_table(r)),
    ("ks1", "KS, multinomial", lambda r: r["test_family"] == "ks_discrete" and is_ks(r) and (r.get("r") or 1) == 1),
    ("ks2", r"KS, $2 \times k$ table", lambda r: r["test_family"] == "ks_discrete" and is_ks(r) and r.get("r") == 2),
    ("cvm", "CvM, AD, Watson", lambda r: r["test_family"] == "ks_discrete" and not is_ks(r)),
    ("ranks", "Mann-Whitney, ties", lambda r: r["test_family"] == "rank_ties"),
    ("uncond", "Barnard, Boschloo", lambda r: r["test_family"] == "unconditional_2x2"),
    ("maxz", r"largest $|z|$", lambda r: r["test_family"] == "maxz_box"),
    ("all", "All tests", lambda r: True),
]
HATCH = dict(facecolor="white", edgecolor=MUTED, hatch="//////", lw=0.4)
OUT_PANELS = [  # (title, class of a row, [(class, legend, style)])
    ("(a) Which exact tool gives the p-value?", tool_class, [
        ("existing", "both, existing tool in less than 10 s", dict(facecolor="#cbcac4")),
        ("exact", "only ours: exact p-value", dict(facecolor="#2a78d6")),
        ("bound", "only ours: decision, by certified bounds", dict(facecolor="#93c0f3")),
        ("nocomp", "ours: exact p-value; no comparison", HATCH)]),
    ("(b) What does the exact p-value change?", approx_class, [
        ("near", "$p_a$ within a factor 2, same decision", dict(facecolor="#cbcac4")),
        ("far", "$p_a$ farther away, same decision", dict(facecolor="#f0a53a")),
        ("diff", "different decision", dict(facecolor="#d03b3b")),
        ("unknown", "same decision, factor not known", HATCH)]),
]


def fig_outcomes():
    plt.rcParams["hatch.linewidth"] = 0.4
    fig, axes = plt.subplots(1, 2, figsize=(FIGW, 3.6))
    fig.subplots_adjust(left=0.232, right=0.83, top=0.885, bottom=0.265, wspace=0.92)
    col = [1.24, 1.48, 1.67, 1.83]  # right ends of the columns of counts, in widths of the panel
    pos = [i + (0.5 if k == "all" else 0) for i, (k, _, _) in enumerate(OUT_TESTS)]
    for ax, (title, cls, classes) in zip(axes, OUT_PANELS):
        for y, (key, _, pred) in zip(pos, OUT_TESTS):
            R = [r for r in WITH if pred(r)]
            c = Counter(cls(r) for r in R)
            assert sum(c[k] for k, _, _ in classes) == len(R)
            M[f"out_{key}_all"] = len(R)
            left = 0.0
            for i, (k, _, style) in enumerate(classes):
                w = 100 * c[k] / len(R)
                M[f"out_{key}_{k}"] = c[k]
                M[f"out_{key}_{k}_pct"] = float(w)
                if w:
                    ax.barh(y, w, left=left, height=0.68, zorder=2, **style)
                    if left:  # white gap between two segments
                        ax.plot([left, left], [y - 0.34, y + 0.34], color="white", lw=0.8, zorder=3, solid_capstyle="butt")
                left += w
                ax.text(col[i], y, f"{c[k]}" if c[k] else "\u2013", transform=ax.get_yaxis_transform(), fontsize=7,
                        ha="right", va="center", color=INK if c[k] else MUTED)
        for i, (_, _, style) in enumerate(classes):  # head of the columns of counts: the color of the class
            ax.add_patch(plt.Rectangle((col[i] - 0.08, -0.98), 0.08, 0.34, transform=ax.get_yaxis_transform(),
                                       clip_on=False, **style))
        ax.set_xlim(0, 100); ax.set_ylim(pos[-1] + 0.5, -0.55)
        ax.set_xticks([0, 25, 50, 75, 100]); ax.set_xlabel("share of the tests (%)", labelpad=1)
        ax.grid(True, axis="x", color=GRID, lw=0.4, zorder=0)
        ax.tick_params(axis="y", length=0)
        ax.set_title(title, fontsize=8, pad=13, loc="left", x=0.0)
        ax.legend(handles=[Patch(label=lab, **style) for _, lab, style in classes], loc="upper left", frameon=False,
                  bbox_to_anchor=(-0.03, -0.15), fontsize=7, handlelength=1.1, handleheight=0.8, labelspacing=0.25,
                  borderaxespad=0)
    axes[0].set_yticks(pos)
    axes[0].set_yticklabels([f"{lab} ({M[f'out_{k}_all']})" for k, lab, _ in OUT_TESTS], fontsize=7, color=INK)
    axes[1].set_yticks(pos); axes[1].set_yticklabels([])
    save(fig, "fig_outcomes.pdf")
    plt.close(fig)


# ------------------------------------------------------------ two-way table: speed against effect
def table_twoway():
    rows = [("exact", "Only ours: exact p-value"), ("bound", "Only ours: certified bounds"),
            ("ten", r"Both: ours $\geq 10$ times faster"), ("two", r"Both: ours $2$--$10$ times faster"),
            ("same", r"Both: ours $< 2$ times faster"), ("nocomp", "No comparison")]
    cols = ["near", "far", "unknown", "diff"]
    num = lambda v: f"{v:,}".replace(",", "\\,")
    cell = lambda a, b: f"{num(a)} ({num(b)})" if a else "0"
    c = Counter((speed_class(r), approx_class(r)) for r in WITH)
    t = Counter((speed_class(r), approx_class(r)) for r in WITH_T)
    papers = defaultdict(set)
    for r in WITH:
        papers[speed_class(r), approx_class(r)].add(r["doi"])
    lines = []
    for k, lab in rows + [("total", "Total")]:
        ks = [k] if k != "total" else [a for a, _ in rows]
        v = [(sum(c[a, b] for a in ks), sum(t[a, b] for a in ks)) for b in cols]
        v.append((sum(a for a, _ in v), sum(b for _, b in v)))
        for b, (x, y) in zip(cols + ["all"], v):
            M[f"tw_{k}_{b}"], M[f"tw_{k}_{b}_nontrivial"] = x, y
        if k == "total":
            lines.append("\\midrule")
        lines.append(" & ".join([lab] + [cell(*x) for x in v]) + " \\\\")
    for k, _ in rows:
        M[f"tw_{k}_diff_papers"] = len(papers[k, "diff"])
    # ours faster (at least 2 times, or the only one) and a different decision
    for name, R in (("", WITH), ("_nontrivial", WITH_T)):
        F = [r for r in R if speed_class(r) in ("exact", "bound", "ten", "two") and approx_class(r) == "diff"]
        M["tw_faster_diff" + name] = len(F)
        M["tw_faster_diff_papers" + name] = len({r["doi"] for r in F})
    M["tw_slower"] = sum(r["time_existing_exact_s"] < r["time_ours_s"] for r in WITH if tool_class(r) == "existing")
    both = [r for r in WITH if speed_class(r) == "ten" and approx_class(r) == "diff"]
    M["tw_ten_diff_existing_ms"] = 1000 * statistics.median(r["time_existing_exact_s"] for r in both)
    (GEN / "table_twoway.tex").write_text(
        "\\setlength{\\tabcolsep}{4.5pt}%\n\\begin{tabular}{@{}lrrrrr@{}}\n\\toprule\n"
        " & \\multicolumn{3}{c}{Same decision, factor between $p_a$ and $p_e$} & Different & \\\\\n\\cmidrule(lr){2-4}\n"
        "Exact tools & $\\leq 2$ & $> 2$ & not known & decision & All \\\\\n\\midrule\n"
        + "\n".join(lines) + "\n\\bottomrule\n\\end{tabular}\n")


# ------------------------------------------------------------ the tests without an exact p-value: which bound decides
BOUNDS = [("binning", "Binning"), ("chernoff", "Chernoff, multinomial"), ("young", "Chernoff, tables (Young)"),
          ("fourier", "Fourier method, tables"), ("dkw", "Inequality for KS")]


def bound_class(r):
    """The method of the recorded upper bound bound_p (the smallest upper bound that we have for the test)."""
    e = r.get("extra") or {}
    if r["test_family"] in TABLE_FAMILIES:
        m = re.search(r"upper: ([a-z-]+)", e.get("bound_detail") or "")
        return {"young": "young", "fourier": "fourier"}[m and m.group(1)]
    if r["test_family"] == "gof_multinomial":  # both bounds are computed
        return "chernoff" if r["bound_p"] < e["bounds"][1] else "binning"
    return "dkw" if "DKW" in (e.get("bound_method") or "") else "binning"


def table_bounds():
    stop = [r for r in WITH if r.get("exact_status") != "ok"]

    def num(v):
        return f"{v:,}".replace(",", "\\,")

    def p_tex(v, r=None):
        if v < 1e-300:
            lg = (r.get("extra") or {}).get("bound_log10") if r else None
            return f"10^{{{lg:.0f}}}" if lg else "{<}10^{-300}"
        if v >= 1e-3:
            return f"{v:.3g}"
        a, b = f"{v:.0e}".split("e")
        return (f"{a} \\cdot " if a != "1" else "") + f"10^{{{int(b)}}}"

    def span(R, f):
        if not R:
            return "---"
        R = sorted(R, key=f)
        a, b = p_tex(f(R[0]), R[0]), p_tex(f(R[-1]), R[-1])
        return f"${a}$" if a == b else f"${a}$--${b}$"

    upper = lambda r: r["bound_p"]
    lower = lambda r: ((r.get("extra") or {}).get("bounds") or [0.0])[0]
    lines = []
    for key, lab in BOUNDS + [("all", "All")]:
        R = [r for r in stop if key == "all" or bound_class(r) == key]
        sig = [r for r in R if r["decision_exact"] is True]
        ns = [r for r in R if r["decision_exact"] is False]
        assert all(upper(r) < r["alpha"] for r in sig) and all(lower(r) >= r["alpha"] for r in ns)
        assert len(sig) + len(ns) == len(R)
        two = sum(lower(r) > 0 for r in R)
        tight = sum(0 < upper(r) <= 2 * lower(r) for r in R)
        n = sorted(r["n"] for r in R)
        M[f"bnd_{key}_tests"], M[f"bnd_{key}_sig"], M[f"bnd_{key}_ns"] = len(R), len(sig), len(ns)
        M[f"bnd_{key}_two"], M[f"bnd_{key}_tight"] = two, tight
        M[f"bnd_{key}_nmin"], M[f"bnd_{key}_nmax"] = num(n[0]), num(n[-1])
        M[f"bnd_{key}_fam"] = dict(Counter(r["test_family"] for r in R))
        if key == "all":
            lines.append("\\midrule")
        lines.append(" & ".join([lab, str(len(R)), num(n[0]) + (f"--{num(n[-1])}" if len(n) > 1 else ""),
                                 str(len(sig)), span(sig, upper), str(len(ns)), span(ns, lower),
                                 f"{two} ({tight})"]) + " \\\\")
    # multinomial tests: binning and the Chernoff bound are both computed
    G = [r for r in stop if r["test_family"] == "gof_multinomial"]
    M["bnd_mult_tests"] = len(G)
    M["bnd_mult_binning"] = sum(bound_class(r) == "binning" for r in G)
    M["bnd_mult_chernoff_alone"] = sum((r.get("extra") or {}).get("chernoff_p", 1.0) < r["alpha"] for r in G)
    (GEN / "table_bounds.tex").write_text(
        "\\setlength{\\tabcolsep}{3pt}%\n\\begin{tabular}{@{}lrrrlrlr@{}}\n\\toprule\n"
        " & & & \\multicolumn{2}{c}{$p < \\alpha$} & \\multicolumn{2}{c}{$p \\geq \\alpha$} & Two-sided \\\\\n"
        "\\cmidrule(lr){4-5}\\cmidrule(lr){6-7}\n"
        "Bound & Tests & $N$ & tests & $p_+$ & tests & $p_-$ & (tight) \\\\\n\\midrule\n"
        + "\n".join(lines) + "\n\\bottomrule\n\\end{tabular}\n")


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


def p_2x2(table, stat):
    """The p-values of a 2 x 2 table: (chi-square law with Yates' correction, exact, mid-p), two-sided.
    exact = P(T >= t) given the totals, with T = X^2 ("chisq") or minus the log of the probability ("prob");
    mid-p = P(T > t) + P(T = t) / 2 (Lancaster 1961)."""
    from scipy.stats import chi2, hypergeom
    (a, b), (c, d) = table
    n1, n2, k, N = a + b, c + d, a + c, a + b + c + d
    if not n1 * n2 * k * (N - k):  # an empty row or column: one possible table, every p-value is 1
        return 1.0, 1.0, 1.0
    xs = range(max(0, k - n2), min(k, n1) + 1)
    pr = [float(v) for v in hypergeom.pmf(list(xs), N, n1, k)]
    if stat == "prob":  # ties: relative 1e-7 on the probability
        p0 = pr[a - xs[0]]
        more, tie = [v < p0 * (1 - 1e-7) for v in pr], [abs(v - p0) <= 1e-7 * p0 for v in pr]
    else:  # X^2 is a constant times (x - n1 k / N)^2
        t = [abs(x * N - n1 * k) for x in xs]
        t0 = abs(a * N - n1 * k)
        more, tie = [v > t0 for v in t], [v == t0 for v in t]
    above, at = sum(v for v, m in zip(pr, more) if m), sum(v for v, m in zip(pr, tie) if m)
    y = max(0.0, abs(a * d - b * c) - N / 2) ** 2 * N / (n1 * n2 * k * (N - k))
    return float(chi2.sf(y, 1)), above + at, above + at / 2


def references(R, by):
    """The decisions of the random sample for other p-values of the 2 x 2 tables. The other tests keep their
    approximate and exact p-values."""
    alt = {}
    for r in R:
        t = r.get("counts")
        t = json.loads(t) if isinstance(t, str) and t else t
        if (r["test_family"].startswith("contingency") and t and len(t) == 2 and len(t[0]) == 2
                and r.get("alternative") == "two-sided" and r.get("exact_status") == "ok"):
            y, e, m = p_2x2(t, r["exact_stat_used"])
            assert abs(e - r["exact_p"]) <= 1e-7 * max(e, 1e-300) + 1e-12, (r["id"], e, r["exact_p"])
            alt[r["id"]] = dict(chi=r["approx_p"], yates=y, exact=e, mid=m)
    M["rs_two"] = len(alt)
    lines = []
    for key, a, b, la, lb in (("ref_chi_exact", "chi", "exact", "$\\chi^2$", "exact"), ("ref_yates_exact", "yates", "exact", "$\\chi^2$, Yates", "exact"),
                              ("ref_chi_mid", "chi", "mid", "$\\chi^2$", "mid-p"), ("ref_yates_mid", "yates", "mid", "$\\chi^2$, Yates", "mid-p")):
        def change(r):
            if r["id"] in alt:
                q = alt[r["id"]]
                return (q[a] < r["alpha"]) != (q[b] < r["alpha"])
            return bool(r.get("decision_change"))
        two = [r for r in R if r["id"] in alt and change(r)]
        sig = sum(alt[r["id"]][a] < r["alpha"] for r in two)
        k = sum(any(change(r) for r in rs) for rs in by.values())
        lo, hi = wilson(k, len(by))
        M[f"rs_{key}_tests"], M[f"rs_{key}_sig"], M[f"rs_{key}_papers"] = len(two), sig, k
        M[f"rs_{key}_pct"], M[f"rs_{key}_lo"], M[f"rs_{key}_hi"] = 100 * k / len(by), lo, hi
        lines.append(f"{la} & {lb} & {len(two)} & {sig} & {len(two) - sig} & {k} ({100 * k / len(by):.0f}\\%, {lo:.0f}--{hi:.0f}\\%) \\\\")
    (GEN / "table_references.tex").write_text(
        "\\begin{tabular}{llrrrr}\n\\toprule\n & & \\multicolumn{3}{c}{$2 \\times 2$ tables with different decisions} & Papers \\\\\n"
        "\\cmidrule(lr){3-5}\nApproximation & Reference & all & only approximation $< \\alpha$ & only reference $< \\alpha$ & (all tests) \\\\\n\\midrule\n"
        + "\n".join(lines) + "\n\\bottomrule\n\\end{tabular}\n")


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
    large = [r for r in R if not small_table(r)]  # larger than 2 x 3: share where the words of the paper name an exact method
    M["rs_exact_large_pct"] = 100 * sum(r.get("method_reported") == "exact" for r in large) / len(large)
    M["rs_exact_large_tests"] = len(large)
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
    checked = [r for r in R if r.get("reporting_error") is not None]  # a printed statistic or p-value
    M["rs_checked"] = len(checked)
    M["rs_error_test_pct"] = 100 * sum(r["reporting_error"] is True for r in checked) / len(checked)
    references(R, by)
    per_paper("repchange", lambda r: r.get("reported_vs_exact_change"))
    # the printed decision of the paper differs from the exact one because of the approximation, and
    # among these: a significant result in the paper that the exact p-value does not support
    per_paper("revapprox", lambda r: r.get("decision_change_cause") == "approximation")
    # a reporting error with another decision: the printed decision is not the one of the approximate p-value,
    # and not the one of the exact p-value
    per_paper("gross", lambda r: r.get("reporting_error") is True and r.get("decision_reported") is not None
              and r["decision_reported"] != r.get("decision_exact") and r["decision_reported"] != r.get("decision_at_reported_alpha_approx"))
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
    fig, ax = plt.subplots(figsize=(0.55 * FIGW, 2.3))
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
    fig_outcomes()
    table_twoway()
    table_bounds()
    numbers()
    print(json.dumps({k: v for k, v in M.items()}, default=str)[:3000])
