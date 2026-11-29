"""Figure 2: rows, meet in the middle and dynamic programming, on small examples.

(a) Rows: k = 3, n = 30, Pearson X^2. The outcomes less extreme than the
    observation form a convex set; each row meets it in an interval, whose
    probability is one binomial term.
(b) Two groups: k = 4. Given the total r of the first group, the groups are
    independent; with the values of the second group sorted, the outcomes
    with T_A + T_B < t for one outcome of the first group are a prefix.
(c) Chain: ordered categories, n = 40. The cumulative counts S_c form a
    Markov chain; for the KS statistic the set D < d is a band, and the
    dynamic program keeps one probability per state (c, S_c).
"""
import math
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import RegularPolygon  # noqa: E402

OUT = Path(__file__).resolve().parents[1] / "figures"
OUT.mkdir(exist_ok=True)

INK, INK2, MUTED = "#1d1d1b", "#52514e", "#898781"
SET, SET_LIGHT, ROW, CELL = "#1baf7a", "#bfe6d6", "#eda100", "#ecebe7"
BLUE = "#2a78d6"

plt.rcParams.update({"font.family": "serif", "font.size": 8, "axes.edgecolor": INK2,
                     "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
                     "axes.linewidth": 0.6, "pdf.fonttype": 42})


def x2(x, p):
    n = sum(x)
    return sum((a - n * q) ** 2 / (n * q) for a, q in zip(x, p))


def panel_rows(ax):
    n, p, xo = 30, (0.6, 0.3, 0.1), (13, 12, 5)
    t = x2(xo, p) * (1 - 1e-8)
    h = math.sqrt(3) / 2
    rows = 0
    for r in range(n + 1):
        inside = [c for c in range(n - r + 1) if x2((n - r - c, c, r), p) < t]
        for c in range(n - r + 1):
            ax.add_patch(RegularPolygon((c + r / 2, r * h), 6, radius=0.56,
                                        facecolor=SET_LIGHT if c in inside else CELL, edgecolor="none"))
        if inside:
            rows += 1
            a, b = min(inside), max(inside)
            ax.plot([a + r / 2, b + r / 2], [r * h, r * h], color=ROW, lw=1.6, solid_capstyle="round")
            ax.plot([a + r / 2, b + r / 2], [r * h, r * h], "o", ms=2, color=INK, mec="none")
    ax.add_patch(plt.Circle((xo[1] + xo[2] / 2, xo[2] * h), 0.62, fill=False, lw=0.9, ec=INK))
    ax.set_xlim(4, 25)
    ax.set_ylim(-4.5, 11)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title("(a) Rows", fontsize=8.5, pad=2)
    ax.text(24.5, -4.3, f"{rows} rows, one binomial probability each", ha="right", va="bottom",
            fontsize=7, color=INK2)


N_T, K_T = 3, 4  # recursion examples: k = 4 counts, n = 3


def tree_nodes():
    """Nodes of the recursion on y_4, y_3, y_2 (y_1 is then fixed), as (level, prefix)."""
    levels = [[()]]
    for lev in range(3):
        nxt = []
        for pre in levels[-1]:
            for y in range(N_T - sum(pre) + 1):
                nxt.append(pre + (y,))
        levels.append(nxt)
    return levels


def draw_tree(ax, levels, x0, x1, cut_rows, title):
    # leaf x positions, then each node at the mean of its leaves
    leaves = levels[3]
    xs = {lf: x0 + (x1 - x0) * i / (len(leaves) - 1) for i, lf in enumerate(leaves)}
    for lev in (2, 1, 0):
        for nd in levels[lev]:
            ch = [c for c in levels[lev + 1] if c[:lev] == nd]
            xs[nd] = sum(xs[c] for c in ch) / len(ch)
    ys = {0: 3.0, 1: 2.0, 2: 1.0, 3: 0.0}
    for lev in range(3):
        for nd in levels[lev + 1]:
            par = nd[:lev]
            faded = cut_rows and lev == 2
            ax.plot([xs[par], xs[nd]], [ys[lev], ys[lev + 1]], color=CELL if faded else MUTED, lw=0.6, zorder=1)
    for lev in range(4):
        for nd in levels[lev]:
            faded = cut_rows and lev == 3
            ax.plot(xs[nd], ys[lev], "o", ms=2.6, color=CELL if faded else INK2, mec="none", zorder=2)
    if cut_rows:
        for nd in levels[2]:
            ch = [c for c in levels[3] if c[:2] == nd]
            a, b = xs[ch[0]], xs[ch[-1]]
            ax.plot([a - 0.12, b + 0.12], [-0.05, -0.05], color=ROW, lw=2.4, solid_capstyle="round", zorder=3)
            ax.plot([xs[nd], (a + b) / 2], [ys[2], -0.05], color=ROW, lw=0.9, zorder=3)
            ax.plot(xs[nd], ys[2], "o", ms=3.4, color=ROW, mec="none", zorder=4)
    if not cut_rows:
        for lev, lab in zip(range(4), ["start", "$y_4$", "$y_3$", "$y_2$"]):
            ax.text(x0 - 0.6, ys[lev], lab, ha="right", va="center", fontsize=6.5, color=INK2)
    ax.text((x0 + x1) / 2, 3.55, title, ha="center", fontsize=7.5, color=INK)


def panel_recursion(ax):
    levels = tree_nodes()
    draw_tree(ax, levels, 0.0, 9.0, False, f"full recursion: {len(levels[3])} outcomes")
    draw_tree(ax, levels, 12.6, 21.6, True, f"rows: {len(levels[2])} binomial terms")
    ax.text(17.1, -0.75, "$(y_2, y_1)$ of a node: one term", ha="center", fontsize=6.5, color=ROW)
    ax.text(4.5, -0.75, "$y_1 = n - y_4 - y_3 - y_2$", ha="center", fontsize=6.5, color=INK2)
    ax.set_xlim(-1.6, 22.2)
    ax.set_ylim(-1.1, 3.9)
    ax.axis("off")
    ax.set_title("(b) Rows cut the last level of the recursion", fontsize=8.5, pad=2)


def panel_mitm(ax):
    # group A = (y_4, y_3): its outcomes, grouped by r = y_4 + y_3; group B = (y_2, y_1) with total n - r
    xa, xm, xb = 2.2, 4.6, 7.0
    for r in range(N_T + 1):
        y = -r * 1.0
        outs_a = "  ".join(f"$({y4},{r - y4})$" for y4 in range(r + 1))
        outs_b = "  ".join(f"$({y2},{N_T - r - y2})$" for y2 in range(N_T - r + 1))
        ax.text(xa, y, outs_a, ha="right", va="center", fontsize=6.5, color=BLUE)
        ax.text(xb, y, outs_b, ha="left", va="center", fontsize=6.5, color=ROW)
        ax.annotate("", xy=(xb - 0.15, y), xytext=(xa + 0.15, y),
                    arrowprops=dict(arrowstyle="<->", color=MUTED, lw=0.6))
        ax.text(xm, y + 0.12, f"$M_A = {r}$", ha="center", va="bottom", fontsize=6.3, color=INK2)
    ax.text(xa, 0.8, "group $A = (y_4, y_3)$: listed", ha="right", fontsize=6.8, color=BLUE)
    ax.text(xb, 0.8, "group $B = (y_2, y_1)$: sorted by $T_B$", ha="left", fontsize=6.8, color=ROW)
    ax.text(xm, -N_T - 0.9, "given $M_A$, the groups are independent: each outcome of $A$\n"
            "meets a prefix of the sorted list of $B$ (one binary search)", ha="center", va="top",
            fontsize=6.5, color=INK2)
    ax.set_xlim(-2.6, 11.8)
    ax.set_ylim(-N_T - 2.0, 1.5)
    ax.axis("off")
    ax.set_title("(c) Meet in the middle", fontsize=8.5, pad=2)


def panel_dp(ax):
    # states (c, S_c): the partial sum of the counts already fixed; paths of the tree that reach the
    # same state are merged
    for c in range(K_T + 1):
        for s in range(N_T + 1):
            if c == 0 and s > 0 or c == K_T and s < N_T:
                continue
            ax.plot(c, s, "o", ms=3.4, color=SET, mec="none", zorder=3)
            if c < K_T:
                for s2 in range(s, N_T + 1):
                    if c + 1 == K_T and s2 < N_T:
                        continue
                    ax.plot([c, c + 1], [s, s2], color=MUTED, lw=0.5, zorder=1)
    ax.set_xticks(range(K_T + 1))
    ax.set_xticklabels(["0", "1", "2", "3", "4"], fontsize=6.5)
    ax.set_yticks(range(N_T + 1))
    ax.tick_params(labelsize=6.5, length=2)
    ax.set_xlabel("counts already fixed, $c$", labelpad=1)
    ax.set_ylabel("state $S_c = y_1 + \\dots + y_c$", labelpad=1)
    for s_ in ("top", "right"):
        ax.spines[s_].set_visible(False)
    ax.set_xlim(-0.3, K_T + 0.3)
    ax.set_ylim(-0.3, N_T + 0.3)
    ax.set_title("(d) Dynamic programming:\none stored mass per state", fontsize=8.5, pad=2)


def main():
    fig = plt.figure(figsize=(6.4, 4.4))
    gs = fig.add_gridspec(2, 3, height_ratios=[1, 1.05], width_ratios=[1.2, 1, 1])
    panel_rows(fig.add_subplot(gs[0, 0]))
    panel_recursion(fig.add_subplot(gs[0, 1:]))
    panel_mitm(fig.add_subplot(gs[1, 0:2]))
    panel_dp(fig.add_subplot(gs[1, 2]))
    fig.subplots_adjust(left=0.02, right=0.99, top=0.94, bottom=0.09, wspace=0.3, hspace=0.3)
    fig.savefig(OUT / "fig_methods.pdf")


if __name__ == "__main__":
    main()
