"""Compare core/exactcounts/unconditional.hpp with scipy.stats.barnard_exact /
boschloo_exact.

Usage (from the repository root):
    python3 core/tests/compare_unconditional.py            # 100 random tables
    python3 core/tests/compare_unconditional.py --timing   # n1 = n2 = 1000, 5000

The script compiles a small C++ driver (source below) into a temporary
directory. Random tables: n1, n2 uniform in [5, 200], all alternatives,
Barnard pooled and unpooled, Boschloo. SciPy calls run in a process pool.
"""
import argparse
import math
import multiprocessing as mp
import os
import subprocess
import sys
import tempfile
import time

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

DRIVER = r"""
#include <chrono>
#include <cstdio>
#include <iostream>
#include <string>
#include "exactcounts/unconditional.hpp"
// stdin lines: "barnard <alt> <pooled 0/1> a b c d" or "boschloo <alt> - a b c d"
// stdout: "<statistic> <pvalue> <seconds>"
int main() {
  std::string test, alt, pooled;
  int a, b, c, d;
  while (std::cin >> test >> alt >> pooled >> a >> b >> c >> d) {
    std::vector<std::vector<int>> t{{a, b}, {c, d}};
    auto t0 = std::chrono::steady_clock::now();
    exactcounts::TestResult r = test == "barnard"
        ? exactcounts::barnard(t, alt, pooled == "1")
        : exactcounts::boschloo(t, alt);
    double s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::printf("%.17g %.17g %.6g\n", r.statistic, r.pvalue, s);
    std::fflush(stdout);
  }
}
"""


def build_driver(tmp):
    src = os.path.join(tmp, "driver.cpp")
    exe = os.path.join(tmp, "driver")
    with open(src, "w") as f:
        f.write(DRIVER)
    subprocess.run(["c++", "-O2", "-std=c++17", "-Wall", "-Wextra",
                    "-I", os.path.join(ROOT, "core"), src, "-o", exe], check=True)
    return exe


def run_cpp(exe, cases):
    lines = "".join(f"{t} {alt} {int(p) if p is not None else '-'} "
                    f"{tab[0][0]} {tab[0][1]} {tab[1][0]} {tab[1][1]}\n"
                    for t, alt, p, tab in cases)
    out = subprocess.run([exe], input=lines, capture_output=True, text=True,
                         check=True, timeout=55).stdout.split("\n")
    return [tuple(float(v) for v in l.split()) for l in out if l.strip()]


def scipy_case(case):
    from scipy.stats import barnard_exact, boschloo_exact
    t, alt, pooled, tab = case
    t0 = time.perf_counter()
    if t == "barnard":
        r = barnard_exact(tab, alternative=alt, pooled=pooled)
    else:
        r = boschloo_exact(tab, alternative=alt)
    return float(r.statistic), float(r.pvalue), time.perf_counter() - t0


def scipy_objective_scan(case, m=5001):
    """max over a uniform grid of SciPy's own objective (same set, same formula).
    Shows whether a larger C++ value is a maximum that shgo missed."""
    from scipy.stats import _hypotests as h
    from scipy.stats import hypergeom
    t, alt, pooled, tab = case
    tab = np.asarray(tab, np.int64)
    n1, n2 = tab.sum(0)
    x1 = np.arange(n1 + 1).reshape(-1, 1)
    x2 = np.arange(n2 + 1).reshape(1, -1)
    if t == "barnard":
        p1, p2 = x1 / n1, x2 / n2
        if pooled:
            p = (x1 + x2) / (n1 + n2)
            v = p * (1 - p) * (1 / n1 + 1 / n2)
        else:
            v = p1 * (1 - p1) / n1 + p2 * (1 - p2) / n2
        with np.errstate(divide="ignore", invalid="ignore"):
            w = np.divide(p1 - p2, np.sqrt(v))
        w[p1 == p2] = 0
        w0 = w[tab[0, 0], tab[0, 1]]
        idx = {"two-sided": np.abs(w) >= abs(w0), "less": w <= w0,
               "greater": w >= w0}[alt]
        alts = [idx]
    else:
        alts = []
        for a in (["less", "greater"] if alt == "two-sided" else [alt]):
            pv = (hypergeom.cdf(x1, n1 + n2, x1 + x2, n1) if a == "less"
                  else hypergeom.cdf(x2, n1 + n2, x1 + x2, n2))
            alts.append(pv <= pv[tab[0, 0], tab[0, 1]] * (1 + 1e-13))
    lc = (h._compute_log_combinations(n1)[x1] + h._compute_log_combinations(n2)[x2])
    best = []
    for idx in alts:
        vals = [h._get_binomial_log_p_value_with_nuisance_param(np.array(pi), x1 + x2, lc, idx)
                for pi in np.linspace(0, 1, m)[1:-1]]
        best.append(math.exp(-min(vals)))
    return min(1.0, 2 * min(best)) if alt == "two-sided" and t == "boschloo" else best[0]


def label(case):
    t, alt, pooled, tab = case
    v = t if t == "boschloo" else f"barnard({'pooled' if pooled else 'unpooled'})"
    return f"{v:18s} {alt:9s} {tab}"


def compare(exe, ntables, seed):
    rng = np.random.default_rng(seed)
    cases = []
    for _ in range(ntables):
        n1, n2 = (int(v) for v in rng.integers(5, 201, 2))
        # pick success rates so that both near-null and strong effects occur
        p1 = rng.uniform(0.05, 0.95)
        p2 = p1 if rng.random() < 0.5 else rng.uniform(0.05, 0.95)
        x1, x2 = int(rng.binomial(n1, p1)), int(rng.binomial(n2, p2))
        tab = [[x1, x2], [n1 - x1, n2 - x2]]
        for alt in ("two-sided", "less", "greater"):
            cases.append(("barnard", alt, True, tab))
            cases.append(("barnard", alt, False, tab))
            cases.append(("boschloo", alt, None, tab))
    t0 = time.perf_counter()
    ours = run_cpp(exe, cases)
    t_cpp = time.perf_counter() - t0
    t0 = time.perf_counter()
    with mp.Pool() as pool:
        ref = pool.map(scipy_case, cases, chunksize=4)
    t_sp = time.perf_counter() - t0
    max_dp = max_ds = 0.0
    diffs = []
    for case, (s, p, _), (rs, rp, _) in zip(cases, ours, ref):
        dp = abs(p - rp)
        ds = 0.0 if (math.isnan(s) and math.isnan(rs)) or s == rs else abs(s - rs) / max(1.0, abs(rs))
        max_dp, max_ds = max(max_dp, dp), max(max_ds, ds)
        if dp > 1e-8:
            diffs.append((case, p, rp))
    print(f"{len(cases)} calls on {ntables} tables (seed {seed})")
    print(f"C++ total {t_cpp:.2f} s, SciPy total {t_sp:.2f} s (process pool)")
    print(f"max |p - p_scipy| = {max_dp:.3g}")
    print(f"max rel |stat - stat_scipy| = {max_ds:.3g}")
    print(f"cases with |dp| > 1e-8: {len(diffs)}")
    with mp.Pool() as pool:
        scans = pool.map(scipy_objective_scan, [c for c, _, _ in diffs])
    for (case, p, rp), scan in zip(diffs, scans):
        who = "C++ larger" if p > rp else "SciPy LARGER"
        print(f"  {label(case)}  C++ {p:.12g}  SciPy {rp:.12g}  {who};"
              f" SciPy objective, 5001-point scan: {scan:.12g}")


def scipy_timed(case, timeout):
    """Run SciPy in a subprocess; None if it does not end within timeout."""
    with mp.Pool(1) as pool:
        res = pool.apply_async(scipy_case, (case,))
        try:
            return res.get(timeout=timeout)
        except mp.TimeoutError:
            pool.terminate()
            return None


def timing(exe, scipy_timeout):
    for n in (1000, 5000):
        x1, x2 = int(0.50 * n), int(0.46 * n)
        tab = [[x1, x2], [n - x1, n - x2]]
        for case in (("barnard", "two-sided", True, tab),
                     ("boschloo", "two-sided", None, tab)):
            (s, p, tc), = run_cpp(exe, [case])
            # SciPy builds (n+1)^2 arrays: at n = 5000 each evaluation is slow;
            # run it only below the timeout.
            r = scipy_timed(case, scipy_timeout) if n <= 1000 or case[0] == "barnard" else None
            if r is None:
                print(f"n={n} {label(case)}: C++ {tc:.3f} s p={p:.10g}; "
                      f"SciPy skipped or > {scipy_timeout} s")
            else:
                print(f"n={n} {label(case)}: C++ {tc:.3f} s, SciPy {r[2]:.2f} s, "
                      f"ratio {r[2] / tc:.0f}x; p C++ {p:.10g} SciPy {r[1]:.10g}")
            sys.stdout.flush()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tables", type=int, default=100)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--timing", action="store_true")
    ap.add_argument("--scipy-timeout", type=float, default=50)
    a = ap.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        exe = build_driver(tmp)
        if a.timing:
            timing(exe, a.scipy_timeout)
        else:
            compare(exe, a.tables, a.seed)


if __name__ == "__main__":
    main()
