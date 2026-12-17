#!/usr/bin/env python3
"""Numbers of the measurements of binning with direct sums against binning with the FFT.

Reads experiments/bench/fft_binning/results/summary.json (written by run.py there);
writes generated/numbers_fft.tex (macros \\Fb..., for math mode).
"""
import json
import math
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
S = json.load(open(REPO / "experiments" / "bench" / "fft_binning" / "results" / "summary.json"))
OUT = REPO / "paper" / "generated" / "numbers_fft.tex"
LINES = ["% written by paper/scripts/fft_numbers.py"]


def put(name, value, what):
    assert name.isalpha(), name
    LINES.append(f"\\newcommand{{\\Fb{name}}}{{{value}}} % {what}")


def num(n):
    """An integer n for math mode: 10^e, a times 10^e, or with a thin space."""
    e = int(round(math.log10(n)))
    if 10 ** e == n:
        return f"10^{{{e}}}" if e >= 4 else f"{n:,}".replace(",", "\\,")
    if n >= 10 ** 4 and n % 10 ** (len(str(n)) - 1) == 0:
        d = len(str(n)) - 1
        return f"{n // 10 ** d} \\times 10^{{{d}}}"
    return f"{n:,}".replace(",", "\\,")


def sci(x):
    e = math.floor(math.log10(x))
    m = x / 10 ** e
    return f"{m:.0f} \\times 10^{{{e}}}" if round(m) != 1 else f"10^{{{e}}}"


def speed(x):
    return f"{x:.1f}" if x < 10 else f"{x:.0f}"


pairs = S["pairs"]
cross = S["crossover"]


def pair(kind, n, target):
    (d,) = [d for d in pairs if d["kind"] == kind and d["n"] == n and d["target"] == target]
    return d


# ---- Benford's law, k = 9, X^2, G = 2048, p near 0.05
c = cross["mult|0.05"]
put("MultFftFrom", num(c["fft_faster_from"]), "Benford, p near 0.05: smallest n of the runs where the FFT is faster")
put("MultDirectUpTo", num(c["direct_faster_up_to"]), "Benford, p near 0.05: largest n of the runs where the direct sums are faster")
put("MultSpeedTop", speed(pair("mult", 1000000, 0.05)["speedup"]), "Benford, n = 1e6, p near 0.05: time of the direct sums / time of the FFT")
c6 = cross["mult|1e-06"]
put("MultFftFromSix", num(c6["fft_faster_from"]), "Benford, p near 1e-6: smallest n of the runs where the FFT is faster")
put("MultSpeedTopSix", speed(pair("mult", 1000000, 1e-6)["speedup"]), "Benford, n = 1e6, p near 1e-6: speed ratio")
put("MultSlowLow", speed(1 / pair("mult", 1000, 0.05)["speedup"]), "Benford, n = 1e3, p near 0.05: time of the FFT / time of the direct sums")
put("ExpMultDirect", f"{S['exponents']['mult|direct']:.2f}", "Benford, p near 0.05, n = 1e4 to 1e6: exponent of n of the time, direct sums")
put("ExpMultFft", f"{S['exponents']['mult|fft']:.2f}", "the same, FFT")
# ---- Cramer-von Mises, k = 10, uniform p, G = 2048, p near 0.05
c = cross["cvm|0.05"]
put("CvmFftFrom", num(c["fft_faster_from"]), "CvM k = 10, p near 0.05: smallest n of the runs where the FFT is faster")
put("CvmDirectUpTo", num(c["direct_faster_up_to"]), "CvM k = 10, p near 0.05: largest n of the runs where the direct sums are faster")
ntop = max(d["n"] for d in pairs if d["kind"] == "cvm")
put("CvmNTop", num(ntop), "CvM: largest n of the runs")
put("CvmSpeedTop", speed(pair("cvm", ntop, 0.05)["speedup"]), "CvM k = 10, largest n, p near 0.05: time of the direct sums / time of the FFT")
ntop2 = max(d["n"] for d in pairs if d["kind"] == "cvm2")
put("CvmTwoNTop", num(ntop2), "CvM of a 2 x k table: largest row total of the runs")
put("CvmTwoSpeedTop", speed(pair("cvm2", ntop2, 0.05)["speedup"]), "CvM 2 x 10 table, largest n, p near 0.05: speed ratio")
put("ExpCvmDirect", f"{S['exponents']['cvm|direct']:.2f}", "CvM, p near 0.05, n = 5000 to the largest: exponent of n of the time, direct sums")
put("ExpCvmFft", f"{S['exponents']['cvm|fft']:.2f}", "the same, FFT")
# ---- error bound of the FFT, over all the runs with p near 0.05 or 1e-6
errs = [d["fft_err"] for d in pairs if d["fft_err"] > 0]
put("ErrMin", sci(min(errs)), "smallest error bound of the FFT (absolute), all the runs")
put("ErrMax", sci(max(errs)), "largest error bound of the FFT (absolute), all the runs")
# ---- width of binning against the formula (k - 2) p log(1/p) / G (CvM, k = 10, direct sums)
dev = max(abs(d["direct_width"] / (8 * d["p"] * math.log(1 / d["p"]) / d["G"]) - 1)
          for d in pairs if d["kind"] in ("cvm", "cvm2"))
put("WidthPct", f"{math.ceil(100 * dev):.0f}", "CvM, k = 10: largest relative difference (percent, rounded up) between the width and (k - 2) p log(1/p) / G")
# ---- binning against Monte Carlo (width 1e-4 at p near 0.05)
bm = S["binning_vs_montecarlo"]
cv = sorted((v for k, v in bm.items() if k.startswith("mc|cvm")), key=lambda v: v["G"])
cv = [v for v in cv if v["upper"] - v["lower"] <= 1e-4][0]
put("McCvmBin", f"{cv['seconds']:.2f}", f"CvM k = 10, n = 500: time of binning with width <= 1e-4 (G = {cv['G']})")
put("McCvmMc", f"{S['montecarlo']['cvm_k10_n500']['seconds']:.1f}", "CvM k = 10, n = 500: time of 5e6 Monte Carlo samples (NumPy)")
b = bm["mc|mult|1000"]
assert b["upper"] - b["lower"] <= 1.05e-4, b
put("McBenBin", f"{b['seconds']:.2f}", f"Benford n = 1000: time of binning to the width {b['upper'] - b['lower']:.2g}")
put("McBenMc", f"{S['montecarlo']['benford_n1000']['seconds']:.1f}", "Benford n = 1000: time of 5e6 Monte Carlo samples (NumPy)")

OUT.write_text("\n".join(LINES) + "\n")
print("\n".join(LINES))
