"""Figures of the three techniques: rows, meet in the middle and dynamic programming.

Stand-alone figures, one per section (k = 4, n = 3 for the last three):
  fig_rows_plane.pdf  rows in the plane of outcomes (k = 3, n = 30, X^2)
  fig_rows_tree.pdf   the recursion tree; full enumeration ends at the leaves, rows one level earlier
  fig_mitm.pdf        meet in the middle: tree of A from the left, tree of B from the right, join on S_A
  fig_dp.pdf          dynamic programming: one row of states S_c per level, arrows = steps x_{c+1}
The old 4-panel figure fig_methods.pdf is no longer written (its panel functions stay for reference).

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


def panel_rows(ax, text_y=-4.3):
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
    ax.text(24.5, text_y, f"{rows} rows, one binomial probability each", ha="right", va="bottom",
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


# ---------------------------------------------------------------------------------------------
# Stand-alone figures, one per section: fig_rows_plane, fig_rows_tree, fig_mitm, fig_dp.
# Each figure has one axes that fills it, with data units in inches (so circles stay round).


def inch_axes(w, h):
    fig = plt.figure(figsize=(w, h))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, w)
    ax.set_ylim(0, h)
    ax.axis("off")
    return fig, ax


def fig_rows_plane():
    fig = plt.figure(figsize=(3.6, 3.6 * 13.4 / 21))
    ax = fig.add_axes([0, 0, 1, 1])
    panel_rows(ax, text_y=-2.2)
    ax.set_title("")
    ax.set_ylim(-2.4, 11)
    fig.savefig(OUT / "fig_rows_plane.pdf")
    plt.close(fig)


def fig_rows_tree():
    W, H = 5.7, 2.35
    fig, ax = inch_axes(W, H)
    levels = tree_nodes()  # prefixes (x_4,), (x_4, x_3), (x_4, x_3, x_2)
    leaves = levels[3]
    x0, dx = 0.5, 0.18
    xs = {lf: x0 + dx * i for i, lf in enumerate(leaves)}
    for lev in (2, 1, 0):
        for nd in levels[lev]:
            ch = [c for c in levels[lev + 1] if c[:lev] == nd]
            xs[nd] = sum(xs[c] for c in ch) / len(ch)
    ys = {0: 2.12, 1: 1.6, 2: 1.08, 3: 0.56}
    for lev in range(3):
        for nd in levels[lev + 1]:
            ax.plot([xs[nd[:lev]], xs[nd]], [ys[lev], ys[lev + 1]], color=MUTED, lw=0.6, zorder=1)
    # nodes, with the value of their count
    ax.plot(xs[()], ys[0], "o", ms=3.2, color=INK2, mec="none", zorder=2)
    for lev in (1, 2, 3):
        for nd in levels[lev]:
            col = ROW if lev == 2 else INK2
            ax.plot(xs[nd], ys[lev], "o", ms=3.6 if lev == 2 else 3.0, color=col, mec="none", zorder=3)
            if lev == 3:
                ax.text(xs[nd], ys[lev] - 0.07, str(nd[-1]), ha="center", va="top", fontsize=6, color=INK2)
            else:
                ax.text(xs[nd] - 0.05, ys[lev] + 0.03, str(nd[-1]), ha="right", va="bottom", fontsize=6,
                        color=ROW if lev == 2 else INK2, zorder=4,
                        bbox=dict(boxstyle="square,pad=0.05", fc="white", ec="none"))
    # rows: each node of level x_3 covers the interval of its leaves with one closed-form term
    for nd in levels[2]:
        ch = [c for c in leaves if c[:2] == nd]
        a, b = xs[ch[0]], xs[ch[-1]]
        ax.plot([a - 0.06, b + 0.06], [0.28, 0.28], color=ROW, lw=2.2, solid_capstyle="round", zorder=3)
    # level names on the left
    for lev, lab in zip(range(4), ["start", "$x_4$", "$x_3$", "$x_2$"]):
        ax.text(0.3, ys[lev], lab, ha="right", va="center", fontsize=7.5, color=INK)
    # what each level measures, on the right
    xr = x0 + dx * (len(leaves) - 1) + 0.25
    ax.text(xr, ys[2], "rows stop here:\none term $P(x_1, x_2 \\mid x_3, x_4)$\n"
            "per node, a binomial\ninterval (bar); " f"{len(levels[2])} terms",
            ha="left", va="center", fontsize=6.8, color=ROW, linespacing=1.25)
    ax.text(xr, ys[3] - 0.12, "full enumeration:\none term $P(x_1, x_2, x_3, x_4)$\n"
            "per leaf, with\n$x_1 = n - x_4 - x_3 - x_2$; " f"{len(leaves)} terms",
            ha="left", va="center", fontsize=6.8, color=INK2, linespacing=1.25)
    fig.savefig(OUT / "fig_rows_tree.pdf")
    plt.close(fig)


# meet in the middle: k = 4, n = 3, Pearson X^2 with pi = (0.3, 0.25, 0.25, 0.2), threshold t = 5
MITM_PI, MITM_T = (0.3, 0.25, 0.25, 0.2), 5.0


def fig_mitm():
    n = N_T
    m = [n * q for q in MITM_PI]

    def g(i, s):  # term of category i + 1 of X^2; kappa = -n
        return s * s / m[i]

    W, H = 5.7, 4.0
    fig, ax = inch_axes(W, H)
    xa_root, xa_key, xa_leaf = 0.2, 0.95, 1.5
    xb_leaf, xb_key, xb_root = W - 1.5, W - 0.95, W - 0.2
    xa_txt, xb_txt = xa_leaf + 0.08, xb_leaf - 0.08
    sp, gap, ytop = 0.19, 0.16, 3.45
    blocks, y = [], ytop
    for r in range(n + 1):
        h = max(r + 1, n - r + 1)
        ya = [y - sp * (i + (h - (r + 1)) / 2) for i in range(r + 1)]
        yb = [y - sp * (i + (h - (n - r + 1)) / 2) for i in range(n - r + 1)]
        blocks.append((r, y, y - sp * (h - 1), ya, yb))
        y -= sp * h + gap
    yroot = (ytop + blocks[-1][2]) / 2
    ax.plot(xa_root, yroot, "o", ms=3.2, color=INK2, mec="none", zorder=3)
    ax.plot(xb_root, yroot, "o", ms=3.2, color=INK2, mec="none", zorder=3)
    ax.text(xa_root, yroot - 0.09, "start", ha="center", va="top", fontsize=6, color=INK2)
    ax.text(xb_root, yroot - 0.09, "start", ha="center", va="top", fontsize=6, color=INK2)
    for r, yt, yb_, ya, yb in blocks:
        ymid = (yt + yb_) / 2
        # band of the key, across the middle
        ax.add_patch(plt.Rectangle((xa_leaf - 0.1, yb_ - sp / 2 - 0.01), xb_leaf - xa_leaf + 0.2,
                                   yt - yb_ + sp + 0.02, facecolor=CELL, edgecolor="none", alpha=0.55, zorder=0))
        # A: start -> key M_A = r -> leaves (x_4, x_3)
        ax.plot([xa_root, xa_key], [yroot, ymid], color=MUTED, lw=0.6, zorder=1)
        ax.plot(xa_key, ymid, "o", ms=3.0, color=BLUE, mec="none", zorder=3)
        ax.text(xa_key - 0.06, ymid, f"$S_A{{=}}{r}$", ha="right", va="center", fontsize=6, color=BLUE, zorder=4,
                bbox=dict(boxstyle="square,pad=0.05", fc="white", ec="none"))
        a_out = []
        for x4, yy in zip(range(r + 1), ya):
            x3 = r - x4
            ax.plot([xa_key, xa_leaf], [ymid, yy], color=MUTED, lw=0.6, zorder=1)
            ax.plot(xa_leaf, yy, "o", ms=2.6, color=BLUE, mec="none", zorder=3)
            ax.text(xa_txt, yy, f"$({x4}, {x3})$", ha="left", va="center", fontsize=6.5, color=BLUE)
            a_out.append((yy, g(3, x4) + g(2, x3)))
        # B: start -> key M_B = n - r -> leaves (x_2, x_1), sorted by T_B
        nb = n - r
        b_out = sorted(((g(1, x2) + g(0, nb - x2), x2) for x2 in range(nb + 1)))
        ax.plot([xb_root, xb_key], [yroot, ymid], color=MUTED, lw=0.6, zorder=1)
        ax.plot(xb_key, ymid, "o", ms=3.0, color=ROW, mec="none", zorder=3)
        ax.text(xb_key + 0.06, ymid, f"$S_B{{=}}{nb}$", ha="left", va="center", fontsize=6, color=ROW, zorder=4,
                bbox=dict(boxstyle="square,pad=0.05", fc="white", ec="none"))
        for (tb, x2), yy in zip(b_out, yb):
            ax.plot([xb_key, xb_leaf], [ymid, yy], color=MUTED, lw=0.6, zorder=1)
            ax.plot(xb_leaf, yy, "o", ms=2.6, color=ROW, mec="none", zorder=3)
            ax.text(xb_txt, yy, f"$({x2}, {nb - x2})$", ha="right", va="center", fontsize=6.5, color=ROW)
        # join: each leaf of A searches the sorted list of B with the same key
        xl, xr = xa_txt + 0.42, xb_txt - 0.45
        for yy, ta in a_out:
            j = sum(tb < MITM_T + n - ta for tb, _ in b_out)
            ycut = yb[0] + sp / 2 - j * sp
            ax.annotate("", xy=(xr - 0.03, ycut), xytext=(xl, yy),
                        arrowprops=dict(arrowstyle="-|>", color=SET, lw=0.7, mutation_scale=6,
                                        shrinkA=0, shrinkB=0))
            ax.plot([xr - 0.03, xb_leaf + 0.05], [ycut, ycut], color=SET, lw=1.1, zorder=2)
    # headers
    yh = ytop + 0.34
    ax.text(xa_root - 0.1, yh, "group $A = (x_4, x_3)$, listed", ha="left", va="center", fontsize=7, color=BLUE)
    ax.text(xb_root + 0.1, yh, "group $B = (x_2, x_1)$,\nsorted by $T_B$ for each key",
            ha="right", va="center", fontsize=7, color=ROW, linespacing=1.2)
    ax.text(W / 2, yh, "join on the key", ha="center", va="center", fontsize=7, color=SET)
    ax.text(W / 2, blocks[-1][2] - sp / 2 - 0.12,
            "each leaf of $A$: one search in the sorted list of $B$ with the same key (green tick);\n"
            "the leaves of $B$ above the tick have $T_A + T_B < t - \\kappa$: their probability is one cumulative sum",
            ha="center", va="top", fontsize=6.5, color=INK2, linespacing=1.3)
    fig.savefig(OUT / "fig_mitm.pdf")
    plt.close(fig)


def fig_dp():
    n, k = N_T, K_T
    W, H = 4.9, 3.95
    fig, ax = inch_axes(W, H)
    xs = {s: 1.25 + 0.95 * s for s in range(n + 1)}
    ys = {c: 3.5 - 0.76 * c for c in range(k + 1)}
    bw, bh = 0.56, 0.24

    def states(c):
        return [0] if c == 0 else [n] if c == k else list(range(n + 1))

    hl_c, hl_s = 2, 2  # the state whose incoming paths are shown
    for c in range(k):
        for s in states(c):
            for s2 in states(c + 1):
                if s2 < s:
                    continue
                hl = c + 1 == hl_c and s2 == hl_s
                ax.annotate("", xy=(xs[s2], ys[c + 1] + bh / 2), xytext=(xs[s], ys[c] - bh / 2),
                            arrowprops=dict(arrowstyle="-|>", color=SET if hl else MUTED, lw=1.0 if hl else 0.5,
                                            mutation_scale=5, shrinkA=0, shrinkB=0),
                            zorder=3 if hl else 1)
                if hl:
                    t = 0.3
                    xm = xs[s] + t * (xs[s2] - xs[s])
                    ym = ys[c] - bh / 2 + t * (ys[c + 1] + bh / 2 - ys[c] + bh / 2)
                    ax.text(xm, ym, f"$x_{c + 1}{{=}}{s2 - s}$", ha="center", va="center", fontsize=5.8, color=SET,
                            bbox=dict(boxstyle="round,pad=0.08", fc="white", ec="none"), zorder=4)
    for c in range(k + 1):
        for s in states(c):
            hl = (c, s) == (hl_c, hl_s)
            ax.add_patch(plt.Rectangle((xs[s] - bw / 2, ys[c] - bh / 2), bw, bh, facecolor=SET_LIGHT,
                                       edgecolor=SET if hl else INK2, lw=1.0 if hl else 0.5, zorder=5))
            ax.text(xs[s], ys[c], f"$v_{c}({s})$", ha="center", va="center", fontsize=7, color=INK, zorder=6)
        ax.text(0.12, ys[c], f"$c = {c}$" + (" (start)" if c == 0 else ""), ha="left", va="center",
                fontsize=7, color=INK)
    for s in range(n + 1):
        ax.text(xs[s], ys[0] + 0.3, f"$S_c = {s}$", ha="center", va="bottom", fontsize=7, color=INK2)
    ax.text(xs[n] + bw / 2 + 0.08, ys[k], "$= P(\\Omega_t)$", ha="left", va="center", fontsize=7, color=INK)
    ax.text(0.12, 0.06, "state $S_c = x_1 + \\dots + x_c$; an arrow adds $x_{c+1}$ = its step; "
            "the green paths merge in $v_2(2)$", ha="left", va="bottom", fontsize=6.5, color=INK2)
    fig.savefig(OUT / "fig_dp.pdf")
    plt.close(fig)


def main():
    fig_rows_plane()
    fig_rows_tree()
    fig_mitm()
    fig_dp()


if __name__ == "__main__":
    main()
