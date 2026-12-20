#!/usr/bin/env python3
"""Section 3.8: ablation of Barnard's test, {SciPy's sum, our sum} x {SciPy's optimizer, our optimizer}.

Reads experiments/bench/unconditional_ablation/results.jsonl (written by run.py of this folder);
writes generated/table_ablation.tex and generated/numbers_ablation.tex.
"""
import json
import math
import statistics
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[2]
RES = REPO / "experiments" / "bench" / "unconditional_ablation" / "results.jsonl"
GEN = REPO / "paper" / "generated"

CELLS = {"scipy|scipy": ("SciPy", r"SciPy (\texttt{shgo})", "SciSci"), "scipy|ours": ("SciPy", "ours", "SciOurs"),
         "ours|scipy": ("ours", r"SciPy (\texttt{shgo})", "OursSci"), "ours|ours": ("ours", "ours", "OursOurs")}
NS = {256: "Small", 2048: "Mid", 65536: "Large"}  # the values of n of the table
LARGE = {64: "A", 256: "B", 1024: "C", 4096: "D", 16384: "E", 65536: "F"}  # names of the larger n in the macros
# optimizers of the part "large": SciPy's (32 points), SciPy's with 256 points, ours, ours with 6 refined maxima (the old choice)
OPTS = {"shgo 32": "Sci", "shgo 256": "SciMore", "ours": "Ours", "ours, 6 refined": "OursLess"}
MISS = 1e-8  # a maximum is missed when the p-value is below the reference by more than this


def slope(ds):
    """Exponent of n: the rule of bench_figures.py (times of at least 1 ms, at most the 5 largest n)."""
    xy = [(math.log(d["n"]), math.log(d["t"])) for d in ds if d["status"] == "ok" and d["t"] >= 1e-3][-5:]
    x, y = np.array(xy).T
    return float(np.polyfit(x, y, 1)[0])


def fmt_t(t):
    """A time with two significant digits, in ms below 1 s."""
    if t is None:
        return "$> 10$~s"
    v, unit = (t, "s") if t >= 0.9995 else (1e3 * t, "ms")
    digits = max(0, 1 - math.floor(math.log10(v)))
    return f"{float(f'{v:.2g}'):.{digits}f}~{unit}"


def gap(v):
    return "none" if v <= MISS else f"{v:.2g}"


def misses(rows, cell):
    g = [r["ref"] - r["p"][cell] for r in rows]
    return sum(v > MISS for v in g), max(g)


def ratio(v):
    return f"{float(f'{v:.2g}'):,.0f}".replace(",", "\\,") if v >= 10 else f"{v:.1f}"


def main():
    rows = [json.loads(line) for line in open(RES)]
    time = {}
    for r in rows:
        if r["kind"] == "time":
            time.setdefault(r["cell"], {})[r["n"]] = r
    quality = [r for r in rows if r["kind"] == "quality"]
    barnard = [r for r in quality if r["test"] != "boschloo"]
    boschloo = [r for r in quality if r["test"] == "boschloo"]
    large = [r for r in rows if r["kind"] == "large"]

    def t(cell, n):
        d = time[cell].get(n)
        return d["t"] if d and d["status"] == "ok" else None

    M = {"Tables": len({r["i"] for r in barnard}), "Calls": len(barnard), "BoschlooCalls": len(boschloo)}
    lines = []
    for c, (s, o, name) in CELLS.items():
        sl = slope(sorted(time[c].values(), key=lambda d: d["n"]))
        k, g = misses(barnard, c)
        kb, gb = misses(boschloo, c)
        lines.append(f"{s} & {o} & " + " & ".join(fmt_t(t(c, n)) for n in NS) + f" & ${sl:.1f}$ & {k} & {gap(g)} \\\\")
        M[f"Exp{name}"] = f"{sl:.1f}"
        M[f"Miss{name}"], M[f"Gap{name}"] = k, gap(g)
        M[f"BoschlooMiss{name}"], M[f"BoschlooGap{name}"] = kb, gap(gb)
        for n, w in NS.items():
            M[f"Time{name}{w}"] = fmt_t(t(c, n))
            if n in time[c] and time[c][n]["calls"]:
                M[f"Evals{name}{w}"] = f"{time[c][n]['calls']:.0f}"
    (GEN / "table_ablation.tex").write_text(
        "\\begin{tabular}{llrrrrrr}\n\\toprule\n"
        f"Sum for one $\\theta$ & Maximum over $\\theta$ & \\multicolumn{{{len(NS)}}}{{c}}{{Time per p-value}} & Exponent & "
        "Missed & Largest \\\\\n"
        f"\\cmidrule(lr){{3-{2 + len(NS)}}}\n & & " + " & ".join(f"$n = {n:,}$".replace(",", "\\,") for n in NS)
        + f" & of $n$ & maxima & gap \\\\\n\\midrule\n" + "\n".join(lines) + "\n\\bottomrule\n\\end{tabular}\n")

    for n, w in NS.items():
        M[f"N{w}"] = f"{n:,}".replace(",", "\\,")
    for n, w in [(256, "Small"), (2048, "Mid")]:
        M[f"SumGainSciOpt{w}"] = ratio(t("scipy|scipy", n) / t("ours|scipy", n))   # our sum, SciPy's optimizer
        M[f"SumGainOurOpt{w}"] = ratio(t("scipy|ours", n) / t("ours|ours", n))     # our sum, our optimizer
        M[f"OptCostSciSum{w}"] = ratio(t("scipy|ours", n) / t("scipy|scipy", n))   # our optimizer, SciPy's sum
        M[f"TotalGain{w}"] = ratio(t("scipy|scipy", n) / t("ours|ours", n))
    for n, w in NS.items():
        M[f"OptCostOurSum{w}"] = f"{t('ours|ours', n) / t('ours|scipy', n):.2g}"   # our optimizer, our sum
        d = time["ours|scipy"][n]
        M[f"ShgoOverheadPct{w}"] = f"{100 * (1 - (d['in_sum'] + d['setup']) / d['t']):.0f}"
    # values of theta of our optimizer / those of SciPy's optimizer, both with our sum, over the sizes of the table
    ev = [time["ours|ours"][n]["calls"] / time["ours|scipy"][n]["calls"] for n in NS
          if n in time["ours|ours"] and n in time["ours|scipy"] and time["ours|scipy"][n]["calls"]]
    M["EvalRatioLo"], M["EvalRatioHi"] = f"{min(ev):.1f}", f"{max(ev):.1f}"
    # cost of the sum for one theta, at the middle n
    for c, name in (("scipy|ours", "Sci"), ("ours|ours", "Ours")):
        d = time[c][2048]
        M[f"PerTheta{name}Mid"] = (f"{1e6 * d['t'] / d['calls']:.2g}~$\\mu$s" if name == "Ours" else
                                     f"{1e3 * d['t'] / d['calls']:.2g}~ms")
    sci = [r["p"]["scipy|scipy"] for r in barnard]
    M["MissPct"] = f"{100 * M['MissSciSci'] / len(barnard):.0f}"
    M["FalseSig"] = sum(p <= 0.05 < r["ref"] for p, r in zip(sci, barnard))  # significant only with the missed maximum
    # the cases of the benchmark at larger n, our sum: missed maxima and largest gap of each optimizer
    M["LargeCases"] = len(large) // len(LARGE)
    for n, w in LARGE.items():
        rs = [r for r in large if r["n"] == n]
        M[f"LargeN{w}"] = f"{n:,}".replace(",", "\\,")
        for c, name in OPTS.items():
            M[f"LargeMiss{name}{w}"], g = misses(rs, c)
            M[f"LargeGap{name}{w}"] = gap(g)
    for c, name in OPTS.items():
        M[f"LargeMiss{name}Total"] = misses(large, c)[0]
    M["LargeTotal"] = len(large)
    meta = {r["part"]: r for r in rows if r["kind"] == "meta"}
    M["ScipyVersion"] = meta["time"]["scipy"]
    (GEN / "numbers_ablation.tex").write_text("".join(f"\\newcommand{{\\Ab{k}}}{{{v}}}\n" for k, v in M.items()))
    print((GEN / "table_ablation.tex").read_text())
    for k, v in M.items():
        print(f"  Ab{k} = {v}")

    # checks printed for the README, not used in the paper
    print("calls of the public functions that differ from their cell:",
          "barnard_exact", max(abs(r["p_scipy"] - r["p"]["scipy|scipy"]) for r in quality),
          "exactcounts", max(abs(r["p_ours"] - r["p"]["ours|ours"]) for r in quality))
    print("same rejection set:", sum(r["same_set"] for r in quality), "of", len(quality))
    print("largest difference between the two sums, same optimizer:",
          "shgo", sorted(abs(r["p"]["scipy|scipy"] - r["p"]["ours|scipy"]) for r in quality)[-3:],
          "ours", max(abs(r["p"]["scipy|ours"] - r["p"]["ours|ours"]) for r in quality))
    print("a cell above the reference by at most", max(max(r["p"].values()) - r["ref"] for r in quality))
    for name, rs in (("Barnard", barnard), ("Boschloo", boschloo)):
        g = [r["ref"] - r["p"]["scipy|scipy"] for r in rs]
        print(name, "SciPy gaps above 1e-8, 1e-6, 1e-4, 1e-3, 1e-2, 0.1:",
              [sum(v > e for v in g) for e in (1e-8, 1e-6, 1e-4, 1e-3, 1e-2, 0.1)],
              "| relative gap above 1 %:", sum(v > 0.01 * r["ref"] for v, r in zip(g, rs)))
        go = [r["ref"] - r["p"]["ours|ours"] for r in rs]
        print(name, "our gaps above 1e-12, 1e-10, 1e-8:", [sum(v > e for v in go) for e in (1e-12, 1e-10, 1e-8)],
              "largest relative gap", max(v / r["ref"] for v, r in zip(go, rs)))
        for n in sorted(rs[0]["shgo"], key=int):
            h = [r["ref"] - r["shgo"][n][0] for r in rs]
            print(f"  shgo with {n} points: {sum(v > MISS for v in h)} missed, largest gap {max(h):.2g},",
                  "median calls", statistics.median(r["shgo"][n][1] for r in rs))
        print("  median calls:", {c: statistics.median(r["calls"][c] for r in rs) for c in CELLS})
    for sub in ("pooled", "unpooled"):
        for alt in ("two-sided", "less", "greater"):
            rs = [r for r in barnard if (r["test"], r["alt"]) == (sub, alt)]
            print(" ", sub, alt, misses(rs, "scipy|scipy"))
    for n in LARGE:
        rs = [r for r in large if r["n"] == n]
        print("large", n, {c: (*misses(rs, c), statistics.median(r["calls"][c] for r in rs)) for c in rs[0]["p"]},
              "| above the reference by at most", max(max(r["p"].values()) - r["ref"] for r in rs))
    print("first 100 tables:", misses([r for r in barnard if r["i"] < 100], "scipy|scipy"),
          "Barnard calls", sum(r["i"] < 100 for r in barnard))


if __name__ == "__main__":
    main()
