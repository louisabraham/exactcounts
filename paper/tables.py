"""Tables and numbers of the paper.

Reads experiments/results/pvalue_vs_resin.csv and experiments/results/pvalue_scaling.csv.
Writes next to this file:

numbers.tex          LaTeX macros with the numbers quoted in the text
table_fixed.tex      p-values at fixed n
table_slopes.tex     fitted exponents of the time against n


Run from the repository root:  python paper/tables.py
"""

import csv
import statistics
from pathlib import Path

import numpy as np

HERE = Path(__file__).parent
med = statistics.median


def fnum(v):
    return None if v in ("", "None", None) else float(v)


def fmt_ms(sec):
    ms = 1e3 * sec
    if ms >= 100:
        return f"{ms:.0f}"
    if ms >= 10:
        return f"{ms:.1f}"
    if ms >= 1:
        return f"{ms:.2f}"
    return f"{ms:.3f}"


def fmt_x(r):
    return f"{r:.0f}" if r >= 10 else f"{r:.1f}"


def sci(x):
    m, e = f"{x:.1e}".split("e")
    return f"{m} \\times 10^{{{int(e)}}}"


def table(caption, label, spec, header, lines, colsep=None):
    sep = f"\\setlength{{\\tabcolsep}}{{{colsep}}}\n" if colsep else ""
    return (f"\\begin{{table}}[t]\n\\centering\n\\caption{{{caption}}}\n\\label{{{label}}}\n"
            f"\\small\n{sep}\\begin{{tabular}}{{{spec}}}\n\\toprule\n{header}\n\\midrule\n"
            + "\n".join(lines) + "\n\\bottomrule\n\\end{tabular}\n\\end{table}\n")


# ── p-values at fixed n ─────────────────────────────────────────────────


def fixed(num):
    rows = list(csv.DictReader(open("experiments/results/pvalue_vs_resin.csv")))
    groups = {}
    for r in rows:
        groups.setdefault((int(r["k"]), int(r["n"]), r["shape"], r["stat"]), []).append(r)

    def ratio(g, a, b):
        return med(float(r[a]) / float(r[b]) for r in g)

    sel = [(3, 10000, "uniform"), (4, 5000, "uniform"), (4, 1000, "skewed"),
           (5, 1000, "skewed"), (6, 200, "uniform"), (6, 200, "skewed"),
           (7, 100, "uniform"), (7, 100, "skewed"), (8, 50, "uniform"), (8, 50, "skewed")]
    lines = []
    for k, n, shape in sel:
        g = groups[(k, n, shape, "chisq")]
        size = med(int(r["em_states"]) / max(int(r["rows_popped"]), 1) for r in g)
        t = {m: fmt_ms(med(float(r[f"{m}_sec"]) for r in g))
             for m in ("em", "rows", "bb")}
        lines.append(f"{k} & {n} & {shape} & {size:.1f} & {t['em']} & {t['bb']} & "
                     f"{t['rows']} & {fmt_x(ratio(g, 'em_sec', 'rows_sec'))} \\\\")
    tex = table(
        r"Pearson $X^2$: time per p-value in ms, median over 10 observations drawn from the null. "
        r"$|B|/|S|$: outcomes evaluated by the shells of ExactMultinom over the size of $S$. "
        r"B\&B: the branch and bound of \citet{bejerano2004}. "
        r"The last column is the median of the per-observation ratios. ``Skewed'' is $\pi_i \propto 2^{-i}$.",
        "tab:fixed", "rrlrrrrr",
        r"$k$ & $n$ & $\pi$ & $|B|/|S|$ & Shells & B\&B & Rows & $\frac{\text{Shells}}{\text{Rows}}$ \\",
        lines, "4pt")
    (HERE / "table_fixed.tex").write_text(tex)

    exact = [r for r in rows if float(r["em_pvalue"]) >= 1e-4 and r["rows_below"] == "False"]
    diff = max(max(abs(float(r["em_pvalue"]) - float(r[f"{m}_pvalue"])) for m in ("rows",))
               for r in exact)
    num["NPairs"] = str(len(exact))
    num["MaxDiff"] = sci(diff)
    num["RowsVsShells"] = f"{max(ratio(g, 'em_sec', 'rows_sec') for g in groups.values()):.0f}"
    with_bb = [g for g in groups.values() if g[0]["bb_sec"] not in ("", "None")]
    num["_rows_vs_bb_fixed"] = max(ratio(g, "bb_sec", "rows_sec") for g in with_bb)


# ── growing n ───────────────────────────────────────────────────────────

SLOPE_METHODS = [("resin", "Shells"), ("bb", "B\\&B"), ("rows", "Rows")]


def slopes(num):
    rows = list(csv.DictReader(open("experiments/results/pvalue_scaling.csv")))
    t = {}
    for r in rows:
        t.setdefault((int(r["k"]), int(r["n"]), r["method"]), []).append(float(r["sec"]))
    t = {key: med(v) for key, v in t.items()}
    ev = {}
    for r in rows:
        ev.setdefault((int(r["k"]), int(r["n"]), r["method"]), []).append(float(r["evaluated"]))
    ev = {key: med(v) for key, v in ev.items()}
    ks = sorted({k for k, _, _ in t})

    def fit(d, k, m):
        ns = sorted(n for kk, n, mm in d if kk == k and mm == m)[-4:]
        if len(ns) < 3:
            return None
        return np.polyfit(np.log(ns), np.log([d[(k, n, m)] for n in ns]), 1)[0]

    lines = []
    for k in ks:
        cells = [f"{fit(t, k, m):.2f}" if fit(t, k, m) is not None else "--" for m, _ in SLOPE_METHODS]
        lines.append(f"{k} & {(k - 1) / 2:.1f} & {(k - 2) / 2:.1f} & " + " & ".join(cells) + r" \\")
    tex = table(
        r"Exponent of $n$ fitted to the median time per p-value over the four largest $n$ that each "
        r"method reached (uniform $\pi$, $X^2$, Figure~\ref{fig:scaling}), against $(k-1)/2$ "
        r"(outcomes) and $(k-2)/2$ (rows).",
        "tab:slopes", "rrrrrr",
        r"$k$ & $\frac{k-1}{2}$ & $\frac{k-2}{2}$ & " + " & ".join(lbl for _, lbl in SLOPE_METHODS) + r" \\",
        lines)
    (HERE / "table_slopes.tex").write_text(tex)

    nodes = {}
    for r in rows:
        if r["method"] == "bb":
            nodes.setdefault((int(r["k"]), int(r["n"]), "bb"), []).append(float(r["region"]))
    nodes = {key: med(v) for key, v in nodes.items()}
    num["BBNodeExp"] = ", ".join(f"{fit(nodes, k, 'bb'):.2f}" for k in ks)
    # exponents of the number of evaluations of the rows method, quoted in the text
    num["EvalExpRows"] = ", ".join(f"{fit(ev, k, 'rows'):.2f}" for k in ks)
    pairs = [(k, n) for k, n, m in t if m == "rows"]
    both = [(k, n) for k, n in pairs if (k, n, "bb") in t]
    num["RowsVsBB"] = f"{max(num.pop('_rows_vs_bb_fixed'), max(t[(k, n, 'bb')] / t[(k, n, 'rows')] for k, n in both)):.0f}"
    num["RowsVsShellsLargest"] = ", ".join(
        f"{t[(k, max(n for kk, n, m in t if kk == k and m == 'resin'), 'resin')] / t[(k, max(n for kk, n, m in t if kk == k and m == 'resin'), 'rows')]:.0f}"
        for k in ks)
    k3 = max(n for kk, n in both if kk == 3)
    num["KThreeN"] = f"10^{{{int(round(np.log10(k3)))}}}"
    for m, name in (("resin", "Shells"), ("rows", "Rows")):
        num[f"KThree{name}"] = fmt_ms(t[(3, k3, m)])


if __name__ == "__main__":
    num = {}
    fixed(num)
    slopes(num)
    tex = "".join(f"\\newcommand{{\\{key}}}{{{val}}}\n" for key, val in sorted(num.items()))
    (HERE / "numbers.tex").write_text(tex)
    print(tex)
