"""Run time against n for exact multinomial p-values (Pearson chi-square).

Methods: ExactMultinom (Resin 2023, shells; patched to stop on chi-square
only), the rows method ("rows") and the branch and bound of Bejerano et al.
(2004) ("bb"). Uniform null p; each observation
has X^2 close to the median of chi2(k-1) (p about 0.5), along one of a few
random directions. For each (k, n) we record the median over draws of the time and of
the number of states each method evaluates. A method stops growing n for a
given k once its median time passes LIMIT seconds.

Usage:
    python experiments/pvalue_scaling.py --rlib RLIB \
        --em-src ExactMultinom/src/multinom_test.cpp \
        --out experiments/results/pvalue_scaling.csv
"""

import argparse
import csv
import statistics
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import numpy as np

from multinomial import _core  # the package of this repository

sys.path.insert(0, str(Path(__file__).parent))
from pvalue_vs_resin import patch_exactmultinom  # noqa: E402

GRID = {
    3: [100, 300, 1000, 3000, 10000, 30000, 100000],
    4: [100, 300, 1000, 3000, 10000, 30000, 100000],
    5: [100, 300, 1000, 3000, 10000, 30000],
    6: [50, 100, 200, 500, 1000, 2000, 4000],
}
LIMIT = 1.0  # seconds per call (median) before a method stops growing n

R_DRIVER = r"""
args <- commandArgs(TRUE)
.libPaths(c(args[1], .libPaths()))
Rcpp::sourceCpp(args[2])
cases <- read.csv(args[3], stringsAsFactors = FALSE)
limit <- as.numeric(args[5])
out <- list(); stopped <- c()
for (kk in unique(cases$k)) {
  for (nn in unique(cases$n[cases$k == kk])) {
    if (kk %in% stopped) next
    g <- cases[cases$k == kk & cases$n == nn, ]
    secs <- c()
    for (r in seq_len(nrow(g))) {
      p <- as.numeric(strsplit(g$p[r], ";")[[1]])
      x <- as.integer(strsplit(g$x[r], ";")[[1]])
      o <- order(p, decreasing = TRUE); p <- p[o]; x <- x[o]
      t0 <- Sys.time(); res <- multinom_test_count(x, p, 0, 2)
      t1 <- as.numeric(Sys.time() - t0, units = "secs")
      if (t1 < 0.05) {
        reps <- ceiling(0.05 / max(t1, 1e-7))
        t0 <- Sys.time(); for (i in seq_len(reps)) multinom_test_count(x, p, 0, 2)
        t1 <- as.numeric(Sys.time() - t0, units = "secs") / reps
      }
      secs <- c(secs, t1)
      out[[length(out) + 1]] <- data.frame(case = g$case[r], p_chisq = res[2],
                                           npts = res[4], sec = t1)
    }
    if (median(secs) > limit) stopped <- c(stopped, kk)
  }
}
write.csv(do.call(rbind, out), args[4], row.names = FALSE)
"""


def make_cases(draws, seed):
    # Observations at a fixed quantile: X^2(x) close to the median of
    # chi2(k-1), so p is about 0.5 and |S| grows smoothly with n. Each draw
    # is a random direction d (sum 0) and x = round(n p + s d).
    from scipy.stats import chi2
    rng = np.random.default_rng(seed)
    cases = []
    for k, ns in GRID.items():
        p = [1.0 / k] * k
        target = chi2.median(k - 1)
        dirs = []
        for _ in range(draws):
            d = rng.normal(size=k)
            dirs.append(d - d.mean())
        for n in ns:
            m = np.array(p) * n
            for d in dirs:
                s_ = np.sqrt(target / np.sum(d * d / m))
                y = m + s_ * d
                x = np.floor(y).astype(int)
                for i in np.argsort(-(y - x))[: n - x.sum()]:
                    x[i] += 1
                x = [int(v) for v in np.clip(x, 0, n)]
                x[int(np.argmax(x))] += n - sum(x)
                cases.append(dict(case=len(cases), k=k, n=n, p=p, x=x))

    return cases


def time_call(fn):
    t0 = time.perf_counter()
    res = fn()
    t1 = time.perf_counter() - t0
    if t1 < 0.05:
        reps = int(np.ceil(0.05 / max(t1, 1e-7)))
        t0 = time.perf_counter()
        for _ in range(reps):
            fn()
        t1 = (time.perf_counter() - t0) / reps
    return res, t1


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rlib")
    ap.add_argument("--em-src")
    ap.add_argument("--out", default="experiments/results/pvalue_scaling.csv")
    ap.add_argument("--draws", type=int, default=5)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--merge-methods", nargs="+", default=None,
                    help="only run these methods and replace their rows "
                         "in the existing --out file (ExactMultinom is not rerun)")
    args = ap.parse_args()

    cases = make_cases(args.draws, args.seed)
    if args.merge_methods:
        merge(args, cases)
        return

    tmp = Path(tempfile.mkdtemp())
    patch_exactmultinom(args.em_src, tmp / "em_count.cpp")
    with open(tmp / "cases.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["case", "k", "n", "p", "x"])
        for c in cases:
            w.writerow([c["case"], c["k"], c["n"], ";".join(repr(v) for v in c["p"]),
                        ";".join(map(str, c["x"]))])
    (tmp / "driver.R").write_text(R_DRIVER)
    print("ExactMultinom ...", flush=True)
    subprocess.run(["Rscript", str(tmp / "driver.R"), args.rlib, str(tmp / "em_count.cpp"),
                    str(tmp / "cases.csv"), str(tmp / "em.csv"), str(LIMIT)], check=True)
    em = {}
    with open(tmp / "em.csv") as f:
        for row in csv.DictReader(f):
            em[int(row["case"])] = row

    rows = run_methods(cases, ("rows", "bb"))
    for c in cases:
        if c["case"] in em:
            r = em[c["case"]]
            rows.append(dict(case=c["case"], k=c["k"], n=c["n"], method="resin",
                             pvalue=float(r["p_chisq"]), region=None,
                             evaluated=int(float(r["npts"])), sec=float(r["sec"])))
    write(args.out, rows)
    summarize(rows)


def write(path, rows):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["case", "k", "n", "method", "pvalue",
                                          "region", "evaluated", "sec"])
        w.writeheader()
        w.writerows(rows)


def merge(args, cases):
    """Rerun some methods and replace their rows in the existing CSV."""
    with open(args.out) as f:
        old = [r for r in csv.DictReader(f) if r["method"] not in args.merge_methods]
    for r in old:
        for key in ("case", "k", "n", "evaluated"):
            r[key] = int(float(r[key]))
        r["sec"] = float(r["sec"])
        r["pvalue"] = float(r["pvalue"])
    new = run_methods(cases, tuple(args.merge_methods))
    ref = {r["case"]: r["pvalue"] for r in old if r["method"] == "resin"}
    for r in new:  # the cases are regenerated from the seed: check them
        if r["case"] in ref:
            assert abs(r["pvalue"] - ref[r["case"]]) < 1e-8, r
    rows = sorted(old + new, key=lambda r: (r["k"], r["n"], r["method"], r["case"]))
    write(args.out, rows)
    summarize(rows)


def run_methods(cases, methods):
    rows = []
    stopped = set()
    for k, ns in GRID.items():
        for n in ns:
            group = [c for c in cases if c["k"] == k and c["n"] == n]
            for method in methods:
                if (k, method) in stopped:
                    continue
                secs = []
                for c in group:
                    res, sec = time_call(lambda: _core.pvalue(
                        c["p"], c["x"], "chisq", 0.0, method, 0.0, 1e-8))
                    secs.append(sec)
                    rows.append(dict(case=c["case"], k=k, n=n, method=method,
                                     pvalue=res["pvalue"], region=res["outcomes"],
                                     evaluated=res["evaluations"], sec=sec))
                if statistics.median(secs) > LIMIT:
                    stopped.add((k, method))
            print(f"k={k} n={n} done", flush=True)
    return rows


def summarize(rows):
    med = statistics.median
    print(f"\n{'k':>2} {'n':>7} | " + " | ".join(f"{m:>18}" for m in ("resin", "rows", "bb")))
    for k in sorted({r["k"] for r in rows}):
        for n in sorted({r["n"] for r in rows if r["k"] == k}):
            cells = []
            for m in ("resin", "rows", "bb"):
                g = [r for r in rows if r["k"] == k and r["n"] == n and r["method"] == m]
                cells.append(f"{1e3 * med(r['sec'] for r in g):>9.3f} ms {med(r['evaluated'] for r in g):>8.2g}"
                             if g else f"{'-':>18}")
            print(f"{k:>2} {n:>7} | " + " | ".join(cells))
    print("\nFitted exponent of median evaluated states and time vs n (largest 4 n):")
    for k in sorted({r["k"] for r in rows}):
        out = []
        for m in ("resin", "rows", "bb"):
            ns = sorted({r["n"] for r in rows if r["k"] == k and r["method"] == m})[-4:]
            if len(ns) < 3:
                out.append(f"{m} -")
                continue
            ev = [med(r["evaluated"] for r in rows if r["k"] == k and r["n"] == n and r["method"] == m) for n in ns]
            tt = [med(r["sec"] for r in rows if r["k"] == k and r["n"] == n and r["method"] == m) for n in ns]
            se = np.polyfit(np.log(ns), np.log(ev), 1)[0]
            st = np.polyfit(np.log(ns), np.log(tt), 1)[0]
            out.append(f"{m} states^{se:.2f} time^{st:.2f}")
        print(f"k={k}: theory (k-1)/2={(k - 1) / 2:.1f}, (k-2)/2={(k - 2) / 2:.1f} | " + " | ".join(out))


if __name__ == "__main__":
    main()
