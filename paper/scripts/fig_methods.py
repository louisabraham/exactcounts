"""Figure 2: the three ways to sum over the outcomes, on small examples.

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


def panel_groups(ax):
    rng = np.random.default_rng(3)
    ta = np.sort(rng.gamma(2.0, 1.0, 14))
    tb = np.sort(rng.gamma(2.0, 1.0, 14))
    t = 4.2
    ax.plot([0, t], [t, 0], color=INK2, lw=0.8, ls="--")
    ax.text(t * 0.7, t * 0.36, r"$T_A + T_B = t$", fontsize=7, color=INK2, rotation=-45,
            rotation_mode="anchor", transform_rotates_text=True)
    ax.plot(ta, np.zeros_like(ta) - 0.25, "|", color=BLUE, ms=6, mew=1.1)
    ax.plot(np.zeros_like(tb) - 0.25, tb, "_", color=ROW, ms=6, mew=1.1)
    u = ta[5]
    pref = tb[tb < t - u]
    ax.plot([u, u], [-0.25, t - u], color=BLUE, lw=0.7, ls=":")
    ax.plot([-0.25, u], [t - u, t - u], color=MUTED, lw=0.6, ls=":")
    ax.plot(np.zeros_like(pref) - 0.25, pref, "_", color=SET, ms=9, mew=2.2)
    ax.annotate("prefix of the\nsorted list $B$", xy=(-0.25, pref.mean()), xytext=(0.7, 3.6),
                fontsize=7, color=INK2, arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.5))
    ax.text(u + 0.1, -0.75, "one outcome of $A$", fontsize=7, color=INK2, ha="left")
    ax.set_xlim(-0.6, 6)
    ax.set_ylim(-1.1, 6)
    ax.set_xlabel(r"$T_A$ (first group)", labelpad=1)
    ax.set_ylabel(r"$T_B$ (second group)", labelpad=1)
    ax.set_xticks([])
    ax.set_yticks([])
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.set_title("(b) Two groups", fontsize=8.5, pad=2)


def panel_chain(ax):
    n, k = 40, 8
    p = np.full(k, 1 / k)
    cum = n * np.cumsum(p)
    d = 0.16 * n
    cs = np.arange(k)
    ax.fill_between(cs, np.maximum(cum - d, 0), np.minimum(cum + d, n), color=SET_LIGHT, lw=0, step=None)
    for c in cs:
        lo, hi = max(0, math.ceil(cum[c] - d)), min(n, math.floor(cum[c] + d))
        ax.plot([c] * (hi - lo + 1), range(lo, hi + 1), "o", ms=1.6, color=SET, mec="none")
    rng = np.random.default_rng(1)
    for _ in range(4):
        s = np.cumsum(rng.multinomial(n, p))
        ax.plot(cs, s, color=INK2, lw=0.6, alpha=0.8)
    ax.plot(cs, cum, color=INK, lw=0.8, ls="--")
    ax.text(5.2, cum[4] - 9, r"$n\Pi_c$", fontsize=7, color=INK)
    ax.set_xlabel("category $c$", labelpad=1)
    ax.set_ylabel(r"cumulative count $S_c$", labelpad=1)
    ax.set_xticks(cs)
    ax.set_xticklabels([str(c) for c in cs], fontsize=6.5)
    ax.set_yticks([0, n])
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.set_title("(c) Chain", fontsize=8.5, pad=2)
    ax.text(0.2, n * 0.92, "band $D < d$:\none state per dot", fontsize=7, color=INK2, va="top")


def main():
    fig, axes = plt.subplots(1, 3, figsize=(6.4, 2.3), gridspec_kw=dict(width_ratios=[1.25, 1, 1]))
    panel_rows(axes[0])
    panel_groups(axes[1])
    panel_chain(axes[2])
    fig.subplots_adjust(left=0.01, right=0.99, top=0.9, bottom=0.14, wspace=0.28)
    fig.savefig(OUT / "fig_methods.pdf")


if __name__ == "__main__":
    main()
