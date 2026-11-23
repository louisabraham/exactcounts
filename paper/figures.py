"""Figures of the paper "Faster exact multinomial tests".

fig_lattice.pdf  - k = 3: outcomes evaluated by Resin's shells, and the rows
                   of the rows method, for one observed vector.
fig_scaling.pdf  - median time against n for k = 3..6 (needs
                   experiments/results/pvalue_scaling.csv).

Run from the repository root:  python paper/figures.py
"""

import csv
import math
import statistics
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import RegularPolygon  # noqa: E402

from multinomial import statistic  # noqa: E402

OUT = Path(__file__).parent / "figures"
OUT.mkdir(exist_ok=True)

# Validated categorical slots (light surface): blue, aqua, yellow, magenta.
# Contrast is below 3:1 for the last three, so the lines have markers and
# direct labels.
C_RESIN, C_SET, C_ROWS, C_BB = "#2a78d6", "#1baf7a", "#eda100", "#e87ba4"
INK, INK2, GRID = "#1d1d1b", "#52514e", "#e4e4e0"
CELL = "#ecebe7"

plt.rcParams.update({
    "font.family": "serif",
    "font.size": 8.5,
    "axes.edgecolor": INK2,
    "axes.labelcolor": INK,
    "xtick.color": INK2,
    "ytick.color": INK2,
    "axes.linewidth": 0.6,
    "pdf.fonttype": 42,
})


# ── Figure 1: lattice ────────────────────────────────────────────────────


def lattice_model(n=30, p=(0.6, 0.3, 0.1), x_obs=(13, 12, 5), stat="chisq"):
    lf = [math.lgamma(t + 1) for t in range(n + 1)]

    def T(x):
        return statistic(x, p, stat)

    def logP(x):
        return lf[n] + sum(x[i] * math.log(p[i]) - lf[x[i]] for i in range(3))

    t_obs = T(x_obs)
    thr = t_obs - 1e-8 * max(abs(t_obs), 1.0)
    # categories already sorted by decreasing p: rows = x[2], cols = x[1]
    cells = {}
    for row in range(n + 1):
        for col in range(n - row + 1):
            x = (n - row - col, col, row)
            cells[row, col] = dict(x=x, inset=T(x) < thr, P=math.exp(logP(x)))
    # Resin: ExactMultinom center and stopping rule
    fl = [math.floor(n * pi) for pi in p]
    for i in range(n - sum(fl)):
        fl[i] += 1
    center = tuple(fl) if logP(x_obs) < logP(fl) else tuple(x_obs)
    for c in cells.values():
        c["dist"] = sum(abs(a - b) for a, b in zip(c["x"], center)) // 2
    r, total = 0, 0.0
    while True:
        new = sum(c["P"] for c in cells.values() if c["dist"] == r and c["inset"])
        total += new
        r += 1
        if not ((new > 0 or r < 2) and total <= 1 - 1e-4 and r < n):
            break
    for c in cells.values():
        c["ball"] = c["dist"] < r
    # rows of the set, with the first outcome outside at each end
    rows = []
    for row in range(n + 1):
        ys = [col for col in range(n - row + 1) if cells[row, col]["inset"]]
        if ys:
            lo, hi = min(ys), max(ys)
            checks = [y for y in (lo - 1, hi + 1) if 0 <= y <= n - row]
            rows.append((row, lo, hi, checks))
    return n, cells, rows, x_obs, center


def hexpos(row, col, n):
    return col + row / 2.0, row * math.sqrt(3) / 2.0


def draw_lattice():
    n, cells, rows, x_obs, center = lattice_model()
    fig, axes = plt.subplots(1, 2, figsize=(5.0, 2.65))
    titles = ["(a) Shells (Resin)", "(b) Rows"]
    n_ball = sum(c["ball"] for c in cells.values())
    ball = [hexpos(r, c, n) for (r, c), v in cells.items() if v["ball"]]
    xs, ys = [b[0] for b in ball], [b[1] for b in ball]
    xlim = (min(xs) - 3, max(xs) + 3)
    ylim = (min(ys) - 4.5, max(ys) + 2.5)
    for ax, title, panel in zip(axes, titles, ("shells", "rows")):
        for (row, col), c in cells.items():
            fc = CELL
            if panel == "shells" and c["ball"]:
                fc = C_SET if c["inset"] else "#a9c8ef"
            elif panel == "rows" and c["inset"]:
                fc = "#bfe6d6"
            x, y = hexpos(row, col, n)
            ax.add_patch(RegularPolygon((x, y), 6, radius=0.56, orientation=0,
                                        facecolor=fc, edgecolor="none"))
        if panel == "rows":
            for row, lo, hi, _ in rows:
                x0, y = hexpos(row, lo, n)
                x1, _ = hexpos(row, hi, n)
                ax.plot([x0, x1], [y, y], color=C_ROWS, lw=1.6, solid_capstyle="round")
                ax.plot([x0, x1], [y, y], "o", ms=2.2, color=INK, mec="none")
        ox, oy = hexpos(x_obs[2], x_obs[1], n)
        ax.add_patch(plt.Circle((ox, oy), 0.62, fill=False, lw=1.0, ec=INK))
        if panel == "shells":
            cx, cy = hexpos(center[2], center[1], n)
            ax.plot([cx], [cy], "+", color=INK, ms=5, mew=1.0)
        ax.set_title(title, fontsize=8.5, color=INK, pad=3)
        ax.set_xlim(*xlim)
        ax.set_ylim(*ylim)
        ax.set_aspect("equal")
        ax.axis("off")
        label = (f"{n_ball} outcomes evaluated" if panel == "shells"
                 else f"{len(rows)} rows: one binomial range each")
        ax.text(xlim[1], ylim[0], label, ha="right", va="bottom", fontsize=7.5, color=INK2)
    fig.subplots_adjust(left=0.01, right=0.99, top=0.9, bottom=0.02, wspace=0.04)
    fig.savefig(OUT / "fig_lattice.pdf")
    plt.close(fig)
    region = sum(c["inset"] for c in cells.values())
    print(f"lattice: region {region}, resin {n_ball}, rows {len(rows)}")


# ── Figure 2: scaling ────────────────────────────────────────────────────

# (key, legend label, end label, color, marker, line style).
METHODS = [("resin", "Shells (Resin)", "Shells", C_RESIN, "o", "-"),
           ("rows", "Rows", "Rows", C_ROWS, "D", "-"),
           ("bb", "B&B (Bejerano)", "B&B", C_BB, "v", "-")]


def draw_scaling(csv_path="experiments/results/pvalue_scaling.csv"):
    rows = list(csv.DictReader(open(csv_path)))
    ks = sorted({int(r["k"]) for r in rows})
    fig, axes = plt.subplots(1, len(ks), figsize=(7.0, 2.35), sharey=False)
    for ax, k in zip(axes, ks):
        ends = []
        for key, label, short, color, marker, ls in METHODS:
            g = [r for r in rows if int(r["k"]) == k and r["method"] == key]
            ns = sorted({int(r["n"]) for r in g})
            if not ns:
                continue
            ts = [1e3 * statistics.median(float(r["sec"]) for r in g if int(r["n"]) == n) for n in ns]
            hollow = ls != "-"
            ax.plot(ns, ts, color=color, lw=1.4, ls=ls, marker=marker, ms=3.6,
                    mfc="white" if hollow else color, mec=color if hollow else "white",
                    mew=0.8 if hollow else 0.5, label=label)
            ends.append([math.log10(ts[-1]), short, ns[-1], ts[-1]])
        ax.set_xscale("log")
        ax.set_yscale("log")
        # direct labels at the line ends, pushed apart vertically
        lo, hi = ax.get_ylim()
        gap = 0.09 * (math.log10(hi) - math.log10(lo))
        ends.sort()
        for i in range(1, len(ends)):
            ends[i][0] = max(ends[i][0], ends[i - 1][0] + gap)
        top = math.log10(hi) - 0.6 * gap
        if ends and ends[-1][0] > top:  # push back below the top edge
            ends[-1][0] = top
            for i in range(len(ends) - 2, -1, -1):
                ends[i][0] = min(ends[i][0], ends[i + 1][0] - gap)
        for ylog, text, xn, yt in ends:
            ax.annotate(text, (xn, yt), xytext=(xn * 1.25, 10 ** ylog), fontsize=6.5,
                        color=INK2, va="center")
        ax.set_title(f"k = {k}", fontsize=8.5, color=INK, pad=3)
        ax.grid(True, which="major", color=GRID, lw=0.5)
        ax.set_axisbelow(True)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        ax.set_xlabel("n")
        ax.margins(x=0.32)
    axes[0].set_ylabel("median time per p-value (ms)")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", ncol=3, frameon=False,
               fontsize=7.5, bbox_to_anchor=(0.5, 1.02))
    fig.subplots_adjust(left=0.09, right=0.985, top=0.8, bottom=0.18, wspace=0.42)
    fig.savefig(OUT / "fig_scaling.pdf")
    plt.close(fig)


if __name__ == "__main__":
    draw_lattice()
    if Path("experiments/results/pvalue_scaling.csv").exists():
        draw_scaling()
