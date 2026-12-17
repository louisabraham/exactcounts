#!/usr/bin/env python3
"""Binning with direct sums against binning with one FFT per step (bench.cpp), and Monte Carlo.

Usage: python3 experiments/bench/fft_binning/run.py [--quick]
Writes results/runs.jsonl (one line per run), results/montecarlo.json and results/summary.json
(read by paper/scripts/fft_numbers.py). Runs that are already in runs.jsonl are skipped, so
the script can stop and restart. One thread; about 30 minutes on an Apple M4 Max.

Cases, with the same number of bins G for the two methods:
  - Benford's law (k = 9, X^2), n = 1e3 to 1e6, p near 0.05, 1e-6 and 1e-12, G = 2048;
  - Cramer-von Mises, k = 10, uniform p, n = 500 to 5e4, the same p, G = 2048;
  - Cramer-von Mises of a 2 x k table (k = 10, two equal row totals), the same p, G = 2048;
  - the automatic choice of the package (multinomial: tol 1e-3).
"""
import json
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
BIN = HERE / "build" / "bench"
RES = HERE / "results"
RUNS = RES / "runs.jsonl"
QUICK = "--quick" in sys.argv

TARGETS = [0.05, 1e-6, 1e-12]
G = 2048
MULT_N = [1000, 3000, 10000, 30000, 100000, 300000, 1000000]
CVM_N = [500, 1000, 2000, 5000, 10000, 20000, 50000]
CVM2_N = [250, 1000, 2500, 10000, 25000]  # each row total
if QUICK:
    MULT_N, CVM_N, CVM2_N = [1000, 10000], [500, 5000], [1000]


def build():
    BIN.parent.mkdir(exist_ok=True)
    subprocess.run(["c++", "-O2", "-std=c++17", "-I", str(ROOT / "core"), str(HERE / "bench.cpp"),
                    "-o", str(BIN)], check=True)


def load():
    out = {}
    if RUNS.exists():
        for line in RUNS.read_text().splitlines():
            r = json.loads(line)
            out[r["key"]] = r
    return out


def bench(key, args, done):
    if key in done:
        return done[key]
    t0 = time.time()
    p = subprocess.run([str(BIN)] + [str(a) for a in args], capture_output=True, text=True, check=True)
    r = json.loads(p.stdout)
    r["key"] = key
    with RUNS.open("a") as f:
        f.write(json.dumps(r) + "\n")
    done[key] = r
    print(f"{key}: {time.time() - t0:.1f} s", flush=True)
    return r


def solve_t(kind, args, done):
    """t of the counts with p near the target (cached as a run)."""
    return bench(f"solve|{kind}|" + "|".join(map(str, args)), [kind] + list(args) + [G, "solve"], done)["t"]


def montecarlo():
    """Time of B = 5e6 Monte Carlo samples (NumPy, one thread): CvM k = 10, n = 500, and X^2 for
    Benford's law, n = 1000 (the statistic of each sample in O(k) operations)."""
    out = {}
    rng = np.random.default_rng(1)
    B, chunk = 5_000_000, 500_000
    k, n = 10, 500
    p = np.full(k, 1 / k)
    P = np.cumsum(p)[:-1]
    t = (p[:-1] + p[1:]) / 2  # weights t_c of the CvM statistic of Choulakian et al.
    t0 = time.time()
    for _ in range(B // chunk):
        x = rng.multinomial(n, p, size=chunk)
        Z = np.cumsum(x, axis=1)[:, :-1] - n * P
        _ = (Z * Z) @ t / n
    out["cvm_k10_n500"] = {"samples": B, "seconds": time.time() - t0}
    pb = np.log10(1 + 1 / np.arange(1, 10))
    n = 1000
    t0 = time.time()
    for _ in range(B // chunk):
        x = rng.multinomial(n, pb, size=chunk)
        _ = ((x - n * pb) ** 2 / (n * pb)).sum(axis=1)
    out["benford_n1000"] = {"samples": B, "seconds": time.time() - t0}
    return out


def main():
    RES.mkdir(exist_ok=True)
    build()
    done = load()
    # Benford's law
    for n in MULT_N:
        for tg in TARGETS:
            t = solve_t("mult", [n, tg], done)
            for m in ("direct", "fft"):
                bench(f"mult|{n}|{tg}|{G}|{m}", ["mult", n, tg, G, m, f"t={t}"], done)
            if n <= 100000:
                bench(f"mult|{n}|{tg}|auto", ["mult", n, tg, G, "auto", f"t={t}"], done)
    # Cramer-von Mises, multinomial counts and 2 x k tables
    for n in CVM_N:
        for tg in TARGETS:
            t = solve_t("cvm", [n, 10, tg], done)
            for m in ("direct", "fft", "auto"):
                bench(f"cvm|{n}|{tg}|{G}|{m}", ["cvm", n, 10, tg, G, m, f"t={t}"], done)
    for n in CVM2_N:
        for tg in TARGETS[:2]:
            t = solve_t("cvm2", [n, n, 10, tg], done)
            for m in ("direct", "fft"):
                bench(f"cvm2|{n}|{tg}|{G}|{m}", ["cvm2", n, n, 10, tg, G, m, f"t={t}"], done)
    # binning against Monte Carlo: certified width 1e-4 at p near 0.05
    t = solve_t("mult", [1000, 0.05], done)
    bench("mc|mult|1000", ["mult", 1000, 0.05, G, "auto", f"t={t}", "tol=2e-3"], done)
    t = solve_t("cvm", [500, 10, 0.05], done)
    for g in (8192, 16384, 32768):
        r = bench(f"mc|cvm|500|{g}", ["cvm", 500, 10, 0.05, g, "auto", f"t={t}"], done)
        if r["upper"] - r["lower"] <= 1e-4:
            break
    mcf = RES / "montecarlo.json"
    if not mcf.exists():
        mcf.write_text(json.dumps(montecarlo(), indent=1) + "\n")
    summarize(done, json.loads(mcf.read_text()))


def summarize(done, mc):
    runs = [r for k, r in done.items() if not k.startswith("solve") and "error" not in r]
    pairs = []
    for r in runs:
        if r["method"] != "direct" or r["key"].startswith("mc"):
            continue
        f = done.get(r["key"].replace("|direct", "|fft"))
        if f is None or "error" in f:
            continue
        p = 0.5 * (r["lower"] + r["upper"])
        pairs.append({
            "kind": r["kind"], "n": r["n"], "target": r["target"], "G": r["G"], "p": p,
            "direct_seconds": r["seconds"], "fft_seconds": f["seconds"],
            "speedup": r["seconds"] / f["seconds"],
            "direct_width": r["upper"] - r["lower"], "fft_width": f["upper"] - f["lower"],
            "fft_err": f["fft_err"],
            "fft_rel_width": (f["upper"] - f["lower"]) / max(f["upper"], 1e-300),
            "direct_rel_width": (r["upper"] - r["lower"]) / max(r["upper"], 1e-300),
        })
    pairs.sort(key=lambda d: (d["kind"], d["target"], d["n"]))
    # crossover: the smallest n from which the FFT is faster, for each kind and target
    cross = {}
    for kind in ("mult", "cvm", "cvm2"):
        for tg in TARGETS:
            ps = [d for d in pairs if d["kind"] == kind and d["target"] == tg]
            faster = [d["n"] for d in ps if d["speedup"] > 1]
            slower = [d["n"] for d in ps if d["speedup"] <= 1]
            cross[f"{kind}|{tg}"] = {"fft_faster_from": min(faster) if faster else None,
                                     "direct_faster_up_to": max(slower) if slower else None}
    # time exponents in n (log-log fit), p near 0.05, n >= 1e4 (mult) or 5000 (cvm)
    expo = {}
    for kind, nmin in (("mult", 10000), ("cvm", 5000)):
        ps = [d for d in pairs if d["kind"] == kind and d["target"] == 0.05 and d["n"] >= nmin]
        if len(ps) >= 2:
            x = np.log([d["n"] for d in ps])
            for m in ("direct", "fft"):
                expo[f"{kind}|{m}"] = float(np.polyfit(x, np.log([d[f"{m}_seconds"] for d in ps]), 1)[0])
    autos = [{k: r[k] for k in ("kind", "n", "target", "G", "fft", "lower", "upper", "seconds", "fft_err")}
             for key, r in done.items() if key.endswith("|auto") and "error" not in r]
    mcr = {key: {k: r[k] for k in ("kind", "n", "G", "lower", "upper", "seconds", "fft")}
           for key, r in done.items() if key.startswith("mc|") and "error" not in r}
    errors = [{k: r.get(k) for k in ("kind", "n", "target", "G", "method", "error")}
              for k2, r in done.items() if "error" in r]
    S = {"pairs": pairs, "crossover": cross, "exponents": expo, "auto": autos,
         "binning_vs_montecarlo": mcr, "montecarlo": mc, "memory_limit": errors}
    (RES / "summary.json").write_text(json.dumps(S, indent=1) + "\n")
    lines = ["| test | n | p | direct (s) | FFT (s) | FFT / direct speed | width direct | width FFT | FFT error bound |",
             "|---|---|---|---|---|---|---|---|---|"]
    for d in pairs:
        lines.append(f"| {d['kind']} | {d['n']} | {d['p']:.2g} | {d['direct_seconds']:.3f} | {d['fft_seconds']:.3f} | "
                     f"{d['speedup']:.2f} | {d['direct_width']:.2g} | {d['fft_width']:.2g} | {d['fft_err']:.2g} |")
    (RES / "summary.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    print(json.dumps(cross, indent=1))
    print(json.dumps(expo, indent=1))


if __name__ == "__main__":
    main()
