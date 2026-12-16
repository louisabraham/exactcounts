"""Exponents of time and operation counts against n, tables and figures.

Reads results/series.jsonl (and results/psweep.jsonl if present). Writes
results/exponents.csv, results/summary.md, figures/fig_dpmitm_scaling.pdf and
figures/fig_dpmitm_level.pdf.

Fits: least squares of log(y) on log(n) over the doubling points of a series
with the method of its largest n. Time: points with t >= 1 ms. Counts:
points with n >= 256. "local": the same fit on the last 3 points.

usage: python3 analyze.py
"""
import json
import math
import os
from collections import defaultdict

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "results")
FIG = os.path.join(HERE, "figures")

INK, INK2, MUTED, GRID = "#1d1d1b", "#52514e", "#898781", "#e4e4e0"
plt.rcParams.update({"font.family": "serif", "font.size": 8, "axes.edgecolor": "#c3c2b7",
                     "axes.linewidth": 0.6, "xtick.color": INK2, "ytick.color": INK2,
                     "axes.labelcolor": INK, "legend.fontsize": 6.5, "xtick.labelsize": 7,
                     "ytick.labelsize": 7, "axes.spines.top": False, "axes.spines.right": False,
                     "pdf.fonttype": 42})
COLORS = ["#2a78d6", "#eb6834", "#1f9e74", "#a050c8", "#c8a000", "#d6336c"]


def load(name):
    p = os.path.join(RES, name)
    out = []
    if os.path.exists(p):
        for line in open(p):
            out.append(json.loads(line))
    return out


def shape_s(fam, s):
    return f"{s[0]}x{s[1]}" if fam == "rxc" else f"2x{s}" if fam == "t2k" else f"k={s}"


def shape_label(fam, s, sl):
    x = shape_s(fam, s)
    if "x" in x:
        x = "$" + x.replace("x", " \\times ") + "$"
    return f"{x} ($n^{{{sl:g}}}$)"


def main_count(d):
    """(name, value) of the main operation count of a point."""
    if d["family"] != "ranks":
        return "entries", d.get("entries_total")
    if d.get("method") == "dp-ranksum":
        return "states", d.get("states_total")
    return "searches", d.get("mitm_searches")


def join_count(d):
    if d["family"] != "ranks":
        return d.get("join_searches")
    if d.get("method") == "dp-ranksum":
        return d.get("states_max")
    return d.get("mitm_listB")


def aux_count(d):
    """tables: transitions of the network (discovery); ranks DP: transitions
    (row, x) kept; MITM: keys."""
    if d["family"] != "ranks":
        return d.get("trans_total")
    if d.get("method") == "dp-ranksum":
        return sum(d["dp_moves_fwd"]) + sum(d["dp_moves_bwd"])
    return d.get("mitm_keys")


def conj(fam, shape, method):
    if fam == "t2k":
        return f"{math.ceil(shape / 2) / 2:g}"
    if fam == "rxc":
        r, c = shape
        return f"{(r - 1) * math.ceil(c / 2) / 2:g} / {(r - 1) * (c - 1) / 2:g}"
    if method == "dp-ranksum":
        return "2.5 (n > k)"
    return f"{math.ceil(shape / 2) / 2:g} (+log)"


def fit(ns, ys):
    ns, ys = np.asarray(ns, float), np.asarray(ys, float)
    m = (ys > 0) & np.isfinite(ys)
    ns, ys = ns[m], ys[m]
    if len(ns) < 2:
        return None
    b = np.polyfit(np.log(ns), np.log(ys), 1)[0]
    loc = np.polyfit(np.log(ns[-3:]), np.log(ys[-3:]), 1)[0] if len(ns) >= 3 else float("nan")
    return float(b), float(loc), int(ns[0]), int(ns[-1]), len(ns)


def series_groups(pts):
    g = defaultdict(list)
    for d in pts:
        if d.get("status") != "ok" or not d.get("exact", True):
            continue
        g[(d["family"], json.dumps(d["shape"]), d["stat"], d["level"])].append(d)
    for v in g.values():
        v.sort(key=lambda d: d["n"])
    return g


def tail_method(v):
    m = v[-1].get("method")
    out = []
    for d in reversed(v):  # the contiguous run of the last method
        if d.get("method") != m:
            break
        out.append(d)
    return m, out[::-1]


def fmt(f):
    if f is None:
        return "-", "-", "-"
    b, loc, n0, n1, k = f
    return f"{b:.2f}", (f"{loc:.2f}" if loc == loc else "-"), f"{n0}-{n1} ({k})"


def summary(pts):
    g = series_groups(pts)
    rows = []
    order = {"t2k": 0, "rxc": 1, "ranks": 2}
    for key in sorted(g, key=lambda k: (order[k[0]], json.loads(k[1]), k[2], -k[3])):
        fam, shape, stat, level = key
        shape = json.loads(shape)
        method, v = tail_method(g[key])
        if level < 0.5:  # only the points whose p is within a factor 10 of the level
            v = [d for d in v if d["p"] > 0 and abs(math.log10(d["p"] / level)) <= 1]
            if not v:
                continue
        vt = [d for d in v if d["t"] >= 1e-3]
        vc = [d for d in v if d["n"] >= (64 if fam == "rxc" else 256)]
        ft = fit([d["n"] for d in vt], [d["t"] for d in vt])
        cname = main_count(v[-1])[0]
        fc = fit([d["n"] for d in vc], [main_count(d)[1] for d in vc])
        fj = fit([d["n"] for d in vc], [join_count(d) for d in vc])
        fw = fit([d["n"] for d in vc], [d["work"] for d in vc])
        fn = fit([d["n"] for d in vc], [aux_count(d) for d in vc])
        ps = [d["p"] for d in vc] or [d["p"] for d in v]
        rows.append(dict(family=fam, shape=shape_s(fam, shape), stat=stat, level=level,
                         method=method.replace("-ranksum", "").replace("rxc-network", "dp+mitm"),
                         t_exp=fmt(ft)[0], t_loc=fmt(ft)[1], t_range=fmt(ft)[2],
                         count=cname, c_exp=fmt(fc)[0], c_loc=fmt(fc)[1], c_range=fmt(fc)[2],
                         join_exp=fmt(fj)[0], aux_exp=fmt(fn)[0], work_exp=fmt(fw)[0],
                         conj=conj(fam, shape, method),
                         p_range=f"{min(ps):.1e}-{max(ps):.1e}", t_max=f"{v[-1]['t']:.3g}",
                         n_max=v[-1]["n"]))
    return rows


def write_tables(rows, pts, psw):
    import csv
    with open(os.path.join(RES, "exponents.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    L = ["# Exponents of time and operation counts against n", "",
         "Generated by analyze.py from results/series.jsonl. Least squares of log y on log n over the "
         "doubling points (time: t >= 1 ms; counts: n >= 256, r x c: n >= 64), on the points of the method used at the "
         "largest n; for the levels 1e-3 and 1e-8, only the points with p within a factor 10 of the level. `loc`: the same fit on the last 3 points. Range: first n - last n (number of points).",
         "",
         "Main count: tables = list entries made by all the DP steps (sum over the stages of the distinct "
         "values kept per node); ranks MITM = searches in the join (entries of the first group); ranks DP = "
         "states (j, s) kept, summed over the levels. `join`: tables = searches in the join (forward entries "
         "at the meeting stage; for 3 columns, the closed-form calls); MITM = entries of the second group; "
         "DP = largest state set. `trans`: tables = transitions of the network (edges node -> child found by "
         "the discovery, all stages); DP = transitions (row j, value x) kept, all levels; MITM = keys (totals of "
         "the first group). `work`: the `work` counter of the package (tables: list entries made + searches + "
         "closed-form calls; MITM: listed points; DP: multiply-adds).",
         "",
         "Conjecture: 2 x k: ceil(k/2)/2; r x c: (r-1) ceil(c/2)/2 / (r-1)(c-1)/2 (Omega_t); rank MITM: "
         "ceil(k/2)/2 up to logs; rank DP: n^2 min(n, sqrt(kn)).", ""]
    hdr = ["family", "shape", "stat", "level", "method", "time exp", "loc", "time range", "count",
           "count exp", "loc", "count range", "join", "trans", "work", "conj.", "p obtained", "t at n max", "n max"]
    keys = ["family", "shape", "stat", "level", "method", "t_exp", "t_loc", "t_range", "count", "c_exp",
            "c_loc", "c_range", "join_exp", "aux_exp", "work_exp", "conj", "p_range", "t_max", "n_max"]
    L.append("| " + " | ".join(hdr) + " |")
    L.append("|" + "---|" * len(hdr))
    for r in rows:
        L.append("| " + " | ".join(str(r[k]) for k in keys) + " |")
    # cost against k at fixed n
    L += ["", "## Cost against k at a fixed n (level 0.5)", ""]
    g = series_groups(pts)
    for fam, stat, n in (("t2k", "prob", 4096), ("t2k", "chisq", 4096), ("ranks", "auto", 1024),
                         ("rxc", "prob", 256), ("rxc", "chisq", 256)):
        L.append(f"**{fam}, {stat}, n = {n}**")
        L.append("")
        L.append("| shape | method | time (s) | main count | join | work |")
        L.append("|---|---|---|---|---|---|")
        for key in sorted(g):
            if key[0] != fam or key[2] != stat or key[3] != 0.5:
                continue
            for d in g[key]:
                if d["n"] == n:
                    L.append(f"| {shape_s(fam, d['shape'])} | {d['method']} | {d['t']:.3g} | "
                             f"{main_count(d)[0]} {main_count(d)[1]} | {join_count(d)} | {d['work']} |")
        L.append("")
    # cost against p at fixed n
    L += ["## Cost against the p-value at a fixed n", "",
          "From results/psweep.jsonl (target level -> p obtained).", ""]
    gp = defaultdict(list)
    for d in psw:
        if d.get("status") == "ok":
            gp[(d["family"], json.dumps(d["shape"]), d["stat"], d["n"])].append(d)
    for key, v in sorted(gp.items()):
        fam, shape, stat, n = key
        v.sort(key=lambda d: -d["level"])
        L.append(f"**{fam} {shape_s(fam, json.loads(shape))}, {stat}, n = {n}**")
        L.append("")
        L.append("| target | p | time (s) | main count | join | work | method |")
        L.append("|---|---|---|---|---|---|---|")
        for d in v:
            L.append(f"| {d['level']:g} | {d['p']:.2e} | {d['t']:.3g} | {main_count(d)[1]} | {join_count(d)} | "
                     f"{d['work']} | {d['method']} |")
        # slope against log(1/p)
        x = [math.log(math.e / d["p"]) for d in v if d["p"] > 0]
        y = [d["work"] for d in v if d["p"] > 0]
        if len(x) >= 3:
            b = np.polyfit(np.log(x), np.log(y), 1)[0]
            L.append("")
            L.append(f"Slope of log work against log log(e/p): {b:.2f}")
        L.append("")
    open(os.path.join(RES, "summary.md"), "w").write("\n".join(L) + "\n")


def ref_line(ax, ns, y_end, slope, label):
    ns = np.asarray(ns, float)
    x0, x1 = ns.min(), ns.max()
    xs = np.array([x0, x1])
    ys = y_end * (xs / x1) ** slope * 1.8
    ax.plot(xs, ys, ls=(0, (2, 2)), color=MUTED, lw=0.7)
    ax.text(x0, ys[0], label, fontsize=6, color=MUTED, ha="left", va="top")


def conj_slope(fam, s, method):
    if fam == "t2k":
        return math.ceil(s / 2) / 2
    if fam == "rxc":
        if list(s) == [3, 3]:
            return 1.5  # last-level bypass
        return (s[0] - 1) * math.ceil(s[1] / 2) / 2
    # dynamic programming: n^2 min(n, sqrt(77 k n)), which is n^3 for n < 77 k
    return 3 if method == "dp-ranksum" else math.ceil(s / 2) / 2


def figures(pts, psw):
    g = series_groups(pts)
    panels = [("t2k", "prob", [4, 5, 6, 8, 10], r"$2 \times k$ tables"),
              ("rxc", "prob", [[3, 3], [3, 4], [3, 5], [4, 4], [4, 5], [5, 5]], r"$r \times c$ tables"),
              ("ranks", "auto", [3, 5, 7, 10, 20, 50], "Mann-Whitney test with ties")]
    fig, axs = plt.subplots(2, 3, figsize=(7.0, 5.0))

    def top(d):  # tables: list entries; MITM: searches; DP: multiply-adds
        if d["family"] == "ranks" and d["method"] == "dp-ranksum":
            return d["work"]
        return main_count(d)[1]

    for j, (fam, stat, shapes, title) in enumerate(panels):
        for i, s in enumerate(shapes):
            v = g.get((fam, json.dumps(s), stat, 0.5))
            if not v:
                continue
            col = COLORS[i % len(COLORS)]
            method = v[-1]["method"]
            sl = conj_slope(fam, s, method)
            for row, (vals, ylo) in enumerate(((v, 0), ([d for d in v if d["t"] >= 1e-4], 1e-4))):
                ax = axs[row, j]
                ns = [d["n"] for d in vals]
                ys = [top(d) if row == 0 else d["t"] for d in vals]
                if not ns:
                    continue
                ax.plot(ns, ys, "-o", ms=2, lw=0.9, color=col,
                        label=shape_label(fam, s, sl) if row == 1 else None)
                if fam == "ranks":  # open marks: the DP method
                    for n_, y_, d in zip(ns, ys, vals):
                        if d["method"] == "dp-ranksum":
                            ax.plot(n_, y_, "s", ms=2.6, mfc="white", color=col, mew=0.7)
                # conjectured slope through the last point
                same = [k for k, d in enumerate(vals) if d["method"] == method]
                if len(same) >= 2 and not (row == 0 and s == [3, 3]):  # 3x3: closed form, lists of 1 stage
                    n1, y1 = ns[same[-1]], ys[same[-1]]
                    n0 = ns[same[0]]
                    xs = np.array([n0, n1], float)
                    ax.plot(xs, y1 * (xs / n1) ** sl, ls=(0, (1.5, 1.5)), color=col, lw=0.7, alpha=0.8)
        axs[0, j].set_title(title, fontsize=8, color=INK)
        for ax in axs[:, j]:
            ax.set_xscale("log", base=2)
            ax.set_yscale("log")
            ax.grid(color=GRID, lw=0.4)
        axs[1, j].set_xlabel("$n$")
        axs[1, j].legend(frameon=False, ncol=2, loc="upper center", bbox_to_anchor=(0.5, -0.25),
                         title="dotted: slope of the proved bound", title_fontsize=6)
    axs[0, 0].set_ylabel("operations (list entries, searches,\nmultiply-adds)")
    axs[1, 0].set_ylabel("time per p-value (s)")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig_dpmitm_scaling.pdf"))
    plt.close(fig)

    # cost against the p-value
    gp = defaultdict(list)
    for d in psw:
        if d.get("status") == "ok":
            gp[(d["family"], json.dumps(d["shape"]), d["stat"], d["n"])].append(d)
    if gp:
        fig, ax = plt.subplots(1, 1, figsize=(3.6, 2.8))
        for i, (key, v) in enumerate(sorted(gp.items())):
            fam, shape, stat, n = key
            v.sort(key=lambda d: -d["p"])
            w0 = v[0]["work"]
            sh = json.loads(shape)
            lab = (f"{shape_s(fam, sh)} {stat}, n={n}" if fam != "ranks" else
                   f"rank sum k={sh} ({v[0]['method'].split('-')[0].upper()}), n={n}")
            ax.plot([math.log(math.e / d["p"]) for d in v], [d["work"] / w0 for d in v], "-o", ms=2, lw=0.9,
                    color=COLORS[i % len(COLORS)], label=lab)
        ax.set_xscale("log")
        ax.set_yscale("log")
        l0 = min(math.log(math.e / d["p"]) for v in gp.values() for d in v)
        xs = np.array([l0, 40.0])
        for sl in (1, 2):
            ax.plot(xs, (xs / l0) ** sl, ls=(0, (1.5, 1.5)), color=MUTED, lw=0.7)
            ax.text(xs[1], (xs[1] / l0) ** sl, f"$\\ell^{{{sl}}}$", fontsize=6, color=MUTED, va="center")
        ax.set_xticks([1, 3, 10, 30])
        ax.set_xticklabels(["1", "3", "10", "30"])
        ax.minorticks_off()
        ax.set_xlabel(r"$\ell = \log(e/p)$")
        ax.set_ylabel("work / work at $p$ near 0.5")
        ax.grid(color=GRID, lw=0.4)
        ax.legend(frameon=False, fontsize=5.5)
        fig.tight_layout()
        fig.savefig(os.path.join(FIG, "fig_dpmitm_level.pdf"))
        plt.close(fig)


def main():
    pts, psw = load("series.jsonl"), load("psweep.jsonl")
    rows = summary(pts)
    write_tables(rows, pts, psw)
    figures(pts, psw)
    print(open(os.path.join(RES, "summary.md")).read())


if __name__ == "__main__":
    main()
