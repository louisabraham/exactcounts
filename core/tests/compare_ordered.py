"""Compare core/exactcounts/ordered.hpp (C++) with the Python reference data/published_tests/tools/dp.py and maxz.py.

Usage (from the repository root):
    python3 core/tests/compare_ordered.py [family ...] [--n-cases 30]
families: ks1 ks2 cvm1 cvm2 watson box maxz (default: all).

A small C++ driver (embedded below) is compiled into a temporary folder; it reads one case
per line on stdin and prints "statistic lo hi seconds".  For each family the script prints
the largest differences with dp.py and the time ratio C++ / Python.

cvm1, cvm2: the C++ grid (method "grid") does one run where dp.py does two.  Its lower
bound is that of dp.py; its upper bound is smaller by about one cell of the grid.
"""
import os
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "data" / "published_tests" / "tools"))
import dp      # noqa: E402
import maxz    # noqa: E402

DRIVER = r"""
#include <chrono>
#include <cstdio>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>
#include "exactcounts/ordered.hpp"
using namespace exactcounts;
template <class T> std::vector<T> rd(std::istringstream &in, int k) {
  std::vector<T> v(k); for (auto &e : v) in >> e; return v;
}
int main() {
  std::string line;
  while (std::getline(std::cin, line)) {
    std::istringstream in(line);
    std::string f; int k; in >> f >> k;
    double a1 = 0; std::string s1, s2;
    if (f == "cvm1") in >> a1 >> s1 >> s2;
    else if (f == "cvm2" || f == "watson" || f == "boxm" || f == "boxh" || f == "maxz") in >> a1;
    std::vector<int> x = rd<int>(in, k);
    std::vector<int> y; std::vector<double> p;
    if (f == "ks2" || f == "cvm2" || f == "boxh") y = rd<int>(in, k); else p = rd<double>(in, k);
    TestResult r;
    auto once = [&]() {
      if (f == "ks1") r = ks_counts(x, p);
      else if (f == "ks2") r = ks_table(x, y);
      else if (f == "cvm1") r = cvm_counts(x, p, s1, s2, (int)a1, "grid");
      else if (f == "cvm2") r = cvm_table(x, y, (int)a1, "grid");
      else if (f == "watson") r = watson_counts(x, p, a1, "grid");
      else if (f == "boxm") { double v = box_multinomial(x, p, (int)a1); r = exact_result(0, v, 0, ""); }
      else if (f == "boxh") { double v = box_hypergeometric(x, y, (int)a1); r = exact_result(0, v, 0, ""); }
      else if (f == "maxz") r = maxz_counts(x, p, a1 != 0);
    };
    int reps = 0; double el = 0;
    auto t0 = std::chrono::steady_clock::now();
    do { once(); ++reps;
      el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    } while (el < 0.05 && reps < 1000);
    std::printf("%.17g %.17g %.17g %.6g\n", r.statistic, r.p_lower, r.p_upper, el / reps);
    std::fflush(stdout);
  }
}
"""


def build_driver(tmp):
    src = os.path.join(tmp, "driver.cpp")
    exe = os.path.join(tmp, "driver")
    with open(src, "w") as f:
        f.write(DRIVER)
    subprocess.run(["c++", "-O2", "-std=c++17", "-Wall", "-Wextra", "-I", str(ROOT / "core"),
                    src, "-o", exe], check=True)
    return exe


def run_cpp(exe, lines):
    out = subprocess.run([exe], input="\n".join(lines) + "\n", capture_output=True, text=True,
                         check=True).stdout.split("\n")
    return [tuple(float(v) for v in o.split()) for o in out if o.strip()]


def timed(f, budget=0.05):
    reps, t0 = 0, time.perf_counter()
    while True:
        r = f()
        reps += 1
        el = time.perf_counter() - t0
        if el >= budget or reps >= 1000:
            return r, el / reps


def fmt(v):
    return " ".join(repr(float(e)) if isinstance(e, (float, np.floating)) else str(int(e))
                    for e in v)


def norm(p):
    """p / sum(p): the C++ functions normalize p; dp.py (except Watson) gets the same p."""
    p = np.asarray(p, float)
    return p / np.sum(p)


def null_p(k):
    p = 1.0 + np.arange(k) / k
    return p / p.sum()


# ---------------------------------------------------------------- cases

def cases_one(m):
    """The cases of the first benchmark of the ordered tests (run_one), then more of the same kind."""
    rng = np.random.default_rng(1)
    out = []
    for k in [5, 8, 12]:
        for n in [20, 100, 500, 2000]:
            p = null_p(k)
            q = p * (1 + 0.6 / np.sqrt(n) * np.linspace(-1, 1, k))
            out.append((rng.multinomial(n, q / q.sum()), p))
    b = np.log10(1 + 1 / np.arange(1, 10))
    out.append((np.array([1146, 612, 457, 393, 274, 259, 216, 199, 175]), b / b.sum()))
    rng = np.random.default_rng(11)
    while len(out) < m:
        k = int(rng.choice([4, 6, 9, 10]))
        n = int(rng.choice([50, 300, 1000]))
        p = rng.uniform(0.3, 1, k)
        p /= p.sum()
        q = p * (1 + 1.0 / np.sqrt(n) * np.linspace(-1, 1, k))
        out.append((rng.multinomial(n, q / q.sum()), p))
    return [(x, norm(p)) for x, p in out[:m]]


def cases_two(m, nmax=50000):
    """The cases of the first benchmark of the ordered tests (run_two), then more of the same kind."""
    rng = np.random.default_rng(2)
    out = [(np.array([76, 13, 7, 5]), np.array([57, 24, 13, 2]))]
    for k in [4, 8]:
        for n in [50, 500, 5000, 50000]:
            p = null_p(k)
            q = p * (1 + 2.0 / np.sqrt(n) * np.linspace(-1, 1, k))
            out.append((rng.multinomial(n, p), rng.multinomial(n, q / q.sum())))
    rng = np.random.default_rng(12)
    while len(out) < 4 * m:
        k = int(rng.choice([3, 5, 6, 10]))
        n1, n2 = int(rng.choice([40, 200, 1000, 3000])), int(rng.choice([60, 300, 2000]))
        p = null_p(k)
        q = p * (1 + 1.5 / np.sqrt(n1) * np.linspace(-1, 1, k))
        out.append((rng.multinomial(n1, p), rng.multinomial(n2, q / q.sum())))
    out = [c for c in out if c[0].sum() + c[1].sum() <= nmax]
    return out[:m]


def cases_box(m):
    """The cases of the first benchmark of the ordered tests (run_box), then more of the same kind."""
    out = []
    for k in [3, 5, 10, 20]:
        for n in [50, 500, 5000, 50000]:
            p = null_p(k)
            out.append((np.floor(n * p + np.sqrt(n * p * (1 - p))).astype(int), p, n))
    rng = np.random.default_rng(13)
    while len(out) < m:
        k = int(rng.choice([4, 7, 12]))
        n = int(rng.choice([100, 1000, 10000]))
        p = rng.uniform(0.3, 1, k)
        p /= p.sum()
        out.append((np.floor(n * p + rng.uniform(0, 2) * np.sqrt(n * p * (1 - p))).astype(int),
                    p, n))
    return [(b, norm(p), n) for b, p, n in out[:m]]


# ---------------------------------------------------------------- families

def fam_ks1(m):
    lines, py = [], []
    for x, p in cases_one(m):
        n = int(x.sum())
        lines.append(f"ks1 {len(x)} {fmt(x)} {fmt(p)}")
        py.append(lambda x=x, p=norm(p), n=n: (dp.ks_stat(x, p),
                                                dp.ks1_pvalue(dp.ks_stat(x, p), p, n)))
    return lines, py, "exact"


def fam_ks2(m):
    lines, py = [], []
    for x, y in cases_two(m):
        lines.append(f"ks2 {len(x)} {fmt(x)} {fmt(y)}")
        py.append(lambda x=x, y=y: (dp.ks2_stat(x, y), dp.ks2_pvalue(x, y)))
    return lines, py, "exact"


def fam_cvm1(m, G=2000):
    lines, py = [], []
    kinds = [("cvm", "p"), ("cvm", "t"), ("ad", "t")]
    for i, (x, p) in enumerate(cases_one(m)):
        st, w = kinds[i % 3]
        n = int(x.sum())
        lines.append(f"cvm1 {len(x)} {G} {st} {w} {fmt(x)} {fmt(p)}")

        def f(x=x, p=norm(p), n=n, st=st, w=w):
            a = dp.cls_weights(p, st, w)
            s = dp.quad_stat(x, p, a)
            return (s,) + tuple(dp.cvm1_bounds(s, p, n, G=G, weights=a))
        py.append(f)
    return lines, py, "bounds"


def fam_cvm2(m, G=2000):
    lines, py = [], []
    for x, y in cases_two(m, nmax=6000):
        lines.append(f"cvm2 {len(x)} {G} {fmt(x)} {fmt(y)}")
        py.append(lambda x=x, y=y: dp.cvm2_bounds(x, y, G=G))
    return lines, py, "bounds"


def fam_watson(m, cells=1e7):
    lines, py = [], []
    rng = np.random.default_rng(14)
    for i in range(m):
        k = [4, 6, 9, 12][i % 4]
        n = [30, 60, 100, 150][(i // 4) % 4]
        p = norm(np.full(k, 1.0 / k) if i % 2 == 0 else null_p(k))
        q = p * (1 + 1.0 / np.sqrt(n) * np.sin(np.arange(k)))
        x = rng.multinomial(n, q / q.sum())
        lines.append(f"watson {k} {cells!r} {fmt(x)} {fmt(p)}")

        def f(x=x, p=p, n=n):
            u = dp.watson_stat(x, p)
            return (u,) + tuple(dp.watson1_bounds(u, p, n, cells=cells))
        py.append(f)
    return lines, py, "bounds"


def fam_box(m):
    lines, py = [], []
    for b, p, n in cases_box(m):
        K = np.round(10 * n * p).astype(int)
        lines.append(f"boxm {len(b)} {n} {fmt(b)} {fmt(p)}")
        py.append(lambda b=b, p=norm(p), n=n: (0.0, dp.box_mult(b, p, n)))
        lines.append(f"boxh {len(b)} {n} {fmt(b)} {fmt(K)}")
        py.append(lambda b=b, K=K, n=n: (0.0, dp.box_hyper(b, K, n)))
    return lines, py, "exact"


def fam_maxz(m):
    lines, py = [], []
    rng = np.random.default_rng(15)
    for i in range(m):
        k = [5, 9, 12, 20][i % 4]
        n = [50, 500, 2000, 5000][(i // 4) % 4]
        p = null_p(k) if i % 2 else np.log10(1 + 1 / np.arange(1, k + 1))
        p = norm(p)
        q = p * (1 + 1.5 / np.sqrt(n) * np.cos(np.arange(k)))
        x = rng.multinomial(n, q / q.sum())
        cc = i % 3 != 2
        lines.append(f"maxz {k} {int(cc)} {fmt(x)} {fmt(p)}")
        py.append(lambda x=x, p=norm(p), cc=cc: maxz.maxz_p(x, p, cc)[::-1])
    return lines, py, "exact"


FAMILIES = dict(ks1=fam_ks1, ks2=fam_ks2, cvm1=fam_cvm1, cvm2=fam_cvm2, watson=fam_watson,
                box=fam_box, maxz=fam_maxz)


def main():
    args = sys.argv[1:]
    m = 30
    if "--n-cases" in args:
        i = args.index("--n-cases")
        m = int(args[i + 1])
        del args[i:i + 2]
    fams = args or list(FAMILIES)
    with tempfile.TemporaryDirectory() as tmp:
        exe = build_driver(tmp)
        for name in fams:
            lines, py, kind = FAMILIES[name](m)
            cpp = run_cpp(exe, lines)
            tp, dmax, rmax, wmax, inside = [], 0.0, 0.0, 0.0, True
            dlo = dhi = 0.0
            for (st, lo, hi, tc), f in zip(cpp, py):
                r, t = timed(f)
                tp.append(t)
                if kind == "exact":
                    pv = r[1]
                    d = abs(pv - lo)
                    dmax = max(dmax, d)
                    if pv > 0:
                        rmax = max(rmax, d / pv)
                else:
                    plo, phi = r[1], r[2]
                    dlo, dhi = max(dlo, abs(plo - lo)), max(dhi, abs(phi - hi))
                    wmax = max(wmax, abs((phi - plo) - (hi - lo)))
                    # the two intervals both contain the true value: they must intersect
                    inside &= max(lo, plo) <= min(hi, phi) + 1e-12
            tc = np.array([c[3] for c in cpp])
            tp = np.array(tp)
            ratio = tc / tp
            head = f"{name:7s} cases={len(cpp):2d} "
            if kind == "exact":
                head += f"max|dp|={dmax:.2e} max rel={rmax:.2e} "
            else:
                head += (f"max|dlo|={dlo:.2e} max|dhi|={dhi:.2e} max|dwidth|={wmax:.2e} "
                         f"intersect={inside} ")
            print(head + f"time C++/Py: total={tc.sum() / tp.sum():.3g} "
                  f"median={np.median(ratio):.3g} max={ratio.max():.3g} "
                  f"(C++ {tc.sum():.3g}s, Py {tp.sum():.3g}s)", flush=True)


if __name__ == "__main__":
    main()
