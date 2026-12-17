#!/usr/bin/env python3
"""Section 4: correctness table, time against n (Figure 3), largest n in 1 s (table).

Reads experiments/bench/results/{frontier.jsonl, frontier_max_n_10s.json, correctness.json};
writes figures/fig_scaling.pdf, generated/table_correctness.tex, generated/table_frontier.tex,
generated/numbers_bench.tex.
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
RES = REPO / "experiments" / "bench" / "results"
FIG = REPO / "paper" / "figures"
GEN = REPO / "paper" / "generated"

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
THEORY = {"gof": lambda s: (s - 2) / 2 if s < 6 else math.ceil(s / 2) / 2}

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


def slope(ds):
    """Exponent of n fitted on the doubling points (n a power of 2) with time >= 1 ms (at most the 5 largest n).

    The bisection points near the time limit cover a factor of only 1.1 to 1.5 in n, so they are not used."""
    xy = [(math.log(d["n"]), math.log(d["t"])) for d in ds if d["status"] == "ok" and d["t"] and d["t"] >= 1e-3
          and d["n"] & (d["n"] - 1) == 0]
    xy = xy[-5:]
    if len(xy) < 3:
        return None
    x, y = np.array(xy).T
    return float(np.polyfit(x, y, 1)[0])


SHOW = {"gof": [3, 5, 8, 12], "t2k": [3, 6, 10], "rxc": [[3, 3], [4, 4], [6, 6]], "ks1": [10, 50], "ks2": [10, 50],
        "ranks": [3, 10, 50], "barnard": [2]}


def fig_scaling(pts):
    fams = ORDER
    fig, axes = plt.subplots(2, 4, figsize=(6.26, 3.6), sharey=True)
    cmap = plt.get_cmap("viridis")
    for ax, fam in zip(axes.flat, fams):
        shapes = SHOW[fam]
        for i, s in enumerate(shapes):
            col = cmap(0.1 + 0.65 * i / max(1, len(shapes) - 1))
            for tool, ls in (("ours", "-"), ("existing", "--")):
                ds = [d for d in pts.get((fam, json.dumps(s), tool), []) if d["status"] == "ok"
                      and d["n"] & (d["n"] - 1) == 0]  # the doubling points; the bisection points make small breaks
                if ds:
                    ax.plot([d["n"] for d in ds], [d["t"] for d in ds], ls, color=col, lw=1.0)
            lab = shape_label(fam, s)
            ours = [d for d in pts.get((fam, json.dumps(s), "ours"), []) if d["status"] == "ok"
                    and d["n"] & (d["n"] - 1) == 0]
            if lab and ours:
                shift = {("ranks", 10): 0.15}.get((fam, s if isinstance(s, int) else None), 1)  # two curves at the same place
                ax.text(ours[-1]["n"] * 1.1, ours[-1]["t"] * shift, lab, fontsize=6.5, color=col, va="center", zorder=5,
                        path_effects=[withStroke(linewidth=1.5, foreground="white")])
        ax.set_xscale("log"); ax.set_yscale("log")
        ax.set_ylim(1e-6, 30)
        ax.axhline(1.0, color=GRID, lw=0.6)
        ax.set_title(NAMES[fam], fontsize=8, pad=3)
        ax.set_xlabel("$n$", labelpad=0)
        ax.grid(True, color=GRID, lw=0.3)
    for ax in axes[:, 0]:
        ax.set_ylabel("time per p-value (s)")
    ax = axes.flat[-1]
    ax.axis("off")
    ax.legend(handles=[Line2D([], [], color=INK2, lw=1, label="ours"),
                       Line2D([], [], color=INK2, lw=1, ls="--", label="existing exact tool")],
              loc="center", frameon=False)
    fig.tight_layout(w_pad=0.4, h_pad=0.8)
    fig.savefig(FIG / "fig_scaling.pdf")
    plt.close(fig)


def fmt_n(v):
    if v is None:
        return "---"
    return f"{v:,}".replace(",", "\\,")


def table_frontier(front):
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
            r = (mo / me) if (mo and me) else None
            ratios[(fam, k[1])] = None if (o.get("capped") and e.get("capped")) else r
            if o.get("capped") and e.get("capped"):
                r = None
            mo_s = "$\\geq 2^{23}$" if o.get("capped") else fmt_n(mo)
            me_s = ("$\\geq 2^{23}$" if e.get("capped") else fmt_n(me)) if me else "$< 16$"
            lines.append(f"{TEXNAMES[fam] if first else ''} & {TOOLS[fam] if first else ''} & {sl} & {me_s} & {mo_s} & "
                         f"{'' if r is None else ('$\\geq$ ' if o.get('capped') else '') + (f'{r:,.0f}'.replace(',', '\\,') if r >= 10 else f'{r:.1f}')} \\\\")
            first = False
        lines.append("\\addlinespace")
    tex = ("\\begin{tabular}{lllrrr}\n\\toprule\n"
           "Test & Existing exact tool & Shape & \\multicolumn{2}{c}{Largest $n$ in 10~s} & Ratio \\\\\n"
           "\\cmidrule(lr){4-5}\n & & & existing & ours & \\\\\n\\midrule\n"
           + "\n".join(lines[:-1]) + "\n\\bottomrule\n\\end{tabular}\n")
    (GEN / "table_frontier.tex").write_text(tex)
    return ratios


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


def main():
    M = {}
    if (RES / "correctness.json").exists():
        table_correctness(json.load(open(RES / "correctness.json")))
    if (RES / "frontier.jsonl").exists():
        pts = load_points()
        fig_scaling(pts)
        sl = {}
        for (fam, s, tool), ds in pts.items():
            v = slope(ds)
            if v is not None:
                sl[f"{fam}|{s}|{tool}"] = v
        json.dump(sl, open(GEN / "bench_slopes.json", "w"), indent=1)
        # agreement of the p-values of the two tools on the same cases
        diffs = []
        by = defaultdict(dict)
        for (fam, s, tool), ds in pts.items():
            for d in ds:
                by[(fam, s, d["n"])][tool] = d
        for k, v in by.items():
            if "ours" in v and "existing" in v:
                for a, b, sa, sb in zip(v["ours"]["p"], v["existing"]["p"], v["ours"]["statuses"], v["existing"]["statuses"]):
                    if sa == "ok" and sb == "ok" and a is not None and b is not None and k[0] != "barnard":
                        diffs.append(abs(a - b))
        M["AgreeCases"] = len(diffs)
        M["AgreeMax"] = f"{max(diffs):.0e}" if diffs else "---"
        fam_d = defaultdict(float)
        for k, v in by.items():
            if "ours" in v and "existing" in v and k[0] != "barnard":
                for a, b_, sa, sb in zip(v["ours"]["p"], v["existing"]["p"], v["ours"]["statuses"], v["existing"]["statuses"]):
                    if sa == "ok" and sb == "ok" and a is not None and b_ is not None:
                        fam_d[k[0]] = max(fam_d[k[0]], abs(a - b_))
        def sci(v):
            e = math.floor(math.log10(v)) if v > 0 else 0
            return f"10^{{{e + 1}}}" if v > 0 else "0"
        for f, v in fam_d.items():
            M["Agree" + {"gof": "Gof", "t2k": "Table", "rxc": "Rxc", "ranks": "Ranks", "ks1": "KsOne", "ks2": "KsTwo"}[f]] = f"${sci(v)}$"
    if (RES / "frontier_max_n_10s.json").exists():
        front = json.load(open(RES / "frontier_max_n_10s.json"))
        ratios = table_frontier(front)
        good = [r for r in ratios.values() if r]
        M["FrontierRatioMin"] = f"{min(good):.1f}" if good else "---"
        M["FrontierRatioMax"] = f"{max(good):.0f}" if good else "---"
    (GEN / "numbers_bench.tex").write_text("".join(f"\\newcommand{{\\{k}}}{{{v}}}\n" for k, v in M.items()))
    print(M)


if __name__ == "__main__":
    main()
