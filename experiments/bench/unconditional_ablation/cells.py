"""The four cells of the ablation: {SciPy's sum, our sum} x {SciPy's optimizer, our optimizer}.

A sum is an object with `objective` and `args`, so that objective(theta, *args) = -log P(theta),
the convention of SciPy. An optimizer takes a sum and returns log p = max over theta of log P(theta).

SciPy's sum: the arrays are built by the code of scipy.stats.barnard_exact / boschloo_exact
(copied, because SciPy has no function for this part), and the sum is SciPy's own private function
scipy.stats._hypotests._get_binomial_log_p_value_with_nuisance_param.
Our sum: the rejection set and the class Evaluator of core/exactcounts/unconditional.hpp, with ctypes.
"""
import ctypes
import math
import os
import subprocess

import numpy as np
from scipy.optimize import shgo
from scipy.stats import _hypotests as sph
from scipy.stats import hypergeom

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..", "..", "..")
LIB = os.path.join(HERE, "build", "ours.so")
TESTS = {"pooled": 0, "unpooled": 1, "boschloo": 2}
ALTS = {"two-sided": 0, "less": 1, "greater": 2}


def build():
    """Compile ours.cpp with the flags of the Release build of the Python package."""
    os.makedirs(os.path.dirname(LIB), exist_ok=True)
    subprocess.run(["c++", "-O3", "-DNDEBUG", "-std=c++17", "-shared", "-fPIC", "-I", os.path.join(ROOT, "core"),
                    os.path.join(HERE, "ours.cpp"), "-o", LIB], check=True)


_lib = None


def lib():
    global _lib
    if _lib is None:
        L = ctypes.CDLL(LIB)
        dbl, i, vp = ctypes.c_double, ctypes.c_int, ctypes.c_void_p
        for name, res, args in [("sum_new", vp, [i] * 6), ("sum_free", None, [vp]), ("sum_eval", dbl, [vp, dbl]),
                                ("sum_count", ctypes.c_longlong, [vp]), ("sum_maximize", dbl, [vp]),
                                ("sum_set", None, [vp, vp]),
                                ("sum_reference", dbl, [vp, i, dbl, ctypes.POINTER(dbl)])]:
            f = getattr(L, name)
            f.restype, f.argtypes = res, args
        _lib = L
    return _lib


# ------------------------------------------------------------------ sums
class SciPySum:
    def __init__(self, table, test="pooled", alternative="two-sided"):
        table = np.asarray(table, dtype=np.int64)
        c1, c2 = table.sum(axis=0)
        x1 = np.arange(c1 + 1, dtype=np.int64).reshape(-1, 1)
        x2 = np.arange(c2 + 1, dtype=np.int64).reshape(1, -1)
        if test == "boschloo":
            if alternative == "less":
                pv = hypergeom.cdf(x1, c1 + c2, x1 + x2, c1)
            else:
                pv = hypergeom.cdf(x2, c1 + c2, x1 + x2, c2)
            index = pv <= pv[table[0, 0], table[0, 1]] * (1 + 1e-13)
        else:
            p1, p2 = x1 / c1, x2 / c2
            if test == "pooled":
                p = (x1 + x2) / (c1 + c2)
                variances = p * (1 - p) * (1 / c1 + 1 / c2)
            else:
                variances = p1 * (1 - p1) / c1 + p2 * (1 - p2) / c2
            with np.errstate(divide="ignore", invalid="ignore"):
                wald = np.divide((p1 - p2), np.sqrt(variances))
            wald[p1 == p2] = 0
            obs = wald[table[0, 0], table[0, 1]]
            if alternative == "two-sided":
                index = np.abs(wald) >= abs(obs)
            elif alternative == "less":
                index = wald <= obs
            else:
                index = wald >= obs
        self.index = index
        self.N = int(c1 + c2)
        log_comb = sph._compute_log_combinations(c1)[x1] + sph._compute_log_combinations(c2)[x2]
        self.args = (x1 + x2, log_comb, index)
        self.objective = sph._get_binomial_log_p_value_with_nuisance_param


class OurSum:
    def __init__(self, table, test="pooled", alternative="two-sided"):
        (a, b), (c, d) = table
        self.n1, self.n2 = int(a + c), int(b + d)
        self.N = self.n1 + self.n2
        self.h = lib().sum_new(TESTS[test], ALTS[alternative], self.n1, self.n2, int(a), int(b))
        self.args = ()
        ev, h = lib().sum_eval, self.h
        self.objective = lambda theta: -ev(h, theta[0])  # shgo gives an array with one value

    def __del__(self):
        lib().sum_free(self.h)

    @property
    def index(self):
        m = np.empty((self.n1 + 1, self.n2 + 1), dtype=np.uint8)
        lib().sum_set(self.h, m.ctypes.data)
        return m.astype(bool)

    def reference(self, G, slack):
        arg = ctypes.c_double()
        v = lib().sum_reference(self.h, G, slack, ctypes.byref(arg))
        return v, arg.value


# ------------------------------------------------------------------ optimizers
def opt_shgo(s, n=32):
    """The call of scipy.stats.barnard_exact and boschloo_exact."""
    return -shgo(s.objective, args=s.args, bounds=((0, 1),), n=n, sampling_method="sobol").fun


def opt_grid(s, n=32, refined=12):
    """Port of maximize_log_p and golden_max of core/exactcounts/unconditional.hpp: same points, same order.

    refined: number of local maxima of the grid that are refined (12 in the package; 6 before)."""
    obj, args = s.objective, s.args

    def f(theta):
        return -float(obj(np.array([theta]), *args))

    M = max(4 * n, 64, math.ceil(4 * math.sqrt(s.N)))
    x = sorted([i / M for i in range(M + 1)] + [0.5 * (1 - math.cos(math.pi * i / M)) for i in range(M + 1)])
    xs = []
    for v in x:
        if not xs or v - xs[-1] > 1e-14:
            xs.append(v)
    xs[0], xs[-1] = 0.0, 1.0
    G = len(xs)
    g = [f(v) for v in xs]
    peaks = [i for i in range(G) if g[i] != -math.inf and (i == 0 or g[i] >= g[i - 1])
             and (i == G - 1 or g[i] >= g[i + 1])]
    peaks.sort(key=lambda i: -g[i])
    best = max(g)
    for i in peaks[:refined]:
        best = max(best, _golden(f, xs[max(0, i - 1)], xs[min(G - 1, i + 1)], 1e-10))
    return best


def _golden(f, lo, hi, tol):
    r = 0.6180339887498948482
    x1, x2 = hi - r * (hi - lo), lo + r * (hi - lo)
    f1, f2 = f(x1), f(x2)
    while hi - lo > tol:
        if f1 >= f2:
            hi, x2, f2 = x2, x1, f1
            x1 = hi - r * (hi - lo)
            f1 = f(x1)
        else:
            lo, x1, f1 = x1, x2, f2
            x2 = lo + r * (hi - lo)
            f2 = f(x2)
    return max(f1, f2)


def opt_core(s):
    """maximize_log_p itself, in C++ (only for our sum)."""
    return lib().sum_maximize(s.h)


def pvalue(logp):
    return min(1.0, max(0.0, math.exp(logp)))


# cell: (sum, optimizer). "ours|ours" runs fully in C++, as the package does.
CELLS = {"scipy|scipy": (SciPySum, opt_shgo), "scipy|ours": (SciPySum, opt_grid),
         "ours|scipy": (OurSum, opt_shgo), "ours|ours": (OurSum, opt_core)}
# our optimizer called from Python with our sum: shows the cost of the Python calls
EXTRA = {"ours|ours_python": (OurSum, opt_grid)}


def run_cell(cell, table, test="pooled", alternative="two-sided"):
    S, opt = {**CELLS, **EXTRA}[cell]
    return pvalue(opt(S(table, test, alternative)))


class Counter:
    """Wraps the objective of a sum: number of calls and time inside the calls."""

    def __init__(self, s):
        import time
        self.calls, self.seconds, obj, clock = 0, 0.0, s.objective, time.perf_counter

        def f(*a):
            t0 = clock()
            v = obj(*a)
            self.seconds += clock() - t0
            self.calls += 1
            return v
        s.objective = f
