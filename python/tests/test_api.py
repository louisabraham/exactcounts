"""The interface: checks of the inputs, time limits, deprecated names, warnings,
Ctrl-C, and the reference cases shared with the R package."""

import inspect
import itertools
import json
import math
import pathlib
import signal
import subprocess
import sys
import time
import warnings

import pytest

import exactcounts as ec
from exactcounts import (TestResult, WideIntervalWarning, barnard_test, boschloo_test, cvm_test,
                         ks_test, mann_whitney_test, multinomial_test, table_test, watson_test)

TESTS = [multinomial_test, table_test, ks_test, cvm_test, watson_test, mann_whitney_test,
         barnard_test, boschloo_test]


# ---- the inputs: counts per category, one rule for all the tests

@pytest.mark.parametrize("bad", [[2.7, 9, 8], [float("nan"), 9, 8], [-1, 9, 8], [2**31, 9, 8],
                                 ["a", 9, 8], [True, 9, 8], [float("inf"), 9, 8]])
def test_counts_are_checked(bad):
    p = [0.2, 0.3, 0.5]
    for f in (lambda: multinomial_test(bad, p), lambda: ks_test(bad, p), lambda: cvm_test(bad, p),
              lambda: watson_test(bad, p), lambda: mann_whitney_test(bad, [1, 2, 3]),
              lambda: table_test([bad, [1, 2, 3]]), lambda: ec.multinomial_statistic(bad, p)):
        with pytest.raises(ValueError, match="counts per category|integers|numbers"):
            f()
    with pytest.raises(ValueError, match="tabulate"):
        multinomial_test(bad, p)


def test_integer_floats_are_counts():
    assert multinomial_test([3.0, 9.0, 8.0], [0.2, 0.3, 0.5]) == multinomial_test([3, 9, 8], [0.2, 0.3, 0.5])
    assert table_test([[3.0, 1], [1, 3]]).pvalue == table_test([[3, 1], [1, 3]]).pvalue


def test_statistic_uses_the_same_counts():
    r = multinomial_test([3, 9, 8], [0.2, 0.3, 0.5])
    assert r.statistic == pytest.approx(ec.multinomial_statistic([3, 9, 8], [0.2, 0.3, 0.5]))


def test_observations_are_not_taken_as_counts():
    with pytest.raises(ValueError, match="tabulate"):
        mann_whitney_test([1.2, 3.4, 5.6], [2.1, 4.3, 0.5])


def test_ks_and_cvm_with_y_by_position_are_errors():
    x, y = [5, 10, 12, 8, 3], [2, 6, 10, 12, 9]
    for f in (ks_test, cvm_test):
        with pytest.raises(ValueError, match="y="):
            f(x, y)
        assert 0 < f(x, y=y).pvalue < 1


def test_p_that_does_not_sum_to_one():
    with pytest.raises(ValueError, match="sum to 1"):
        watson_test([3, 4, 5], [1, 1, 1])
    with pytest.warns(DeprecationWarning, match="sum to 1"):
        r = multinomial_test([3, 9, 8], [2, 3, 5])
    assert r.pvalue == multinomial_test([3, 9, 8], [0.2, 0.3, 0.5]).pvalue


def test_zero_probability():
    assert multinomial_test([3, 9, 0], [0.4, 0.6, 0.0]).pvalue == multinomial_test([3, 9], [0.4, 0.6]).pvalue
    r = multinomial_test([3, 9, 1], [0.4, 0.6, 0.0])
    assert r.pvalue == 0.0 and "p = 0" in r.note
    assert ks_test([3, 9, 0], [0.4, 0.6, 0.0]).pvalue == ks_test([3, 9], [0.4, 0.6]).pvalue
    for f in (ks_test, cvm_test, watson_test):
        r = f([3, 9, 1], [0.4, 0.6, 0.0])
        assert r.pvalue == 0.0 and "p = 0" in r.note


def test_huge_totals_are_errors():
    with pytest.raises(ValueError):
        barnard_test([[2_000_000_000, 1], [2_000_000_000, 1]])
    with pytest.raises(ValueError):
        table_test([[2_000_000_000, 1], [2_000_000_000, 1]])


def test_one_row_table():
    r = table_test([[3, 1, 2]])
    assert r.pvalue == 1.0 and r.exact and r.method == "trivial"


# ---- options: max_seconds for every test, method names

def test_every_test_has_max_seconds_60():
    for f in TESTS:
        assert inspect.signature(f).parameters["max_seconds"].default == 60.0, f.__name__


def test_max_seconds_values():
    a = ks_test([3, 4, 5], [0.2, 0.3, 0.5], max_seconds=None)
    assert a == ks_test([3, 4, 5], [0.2, 0.3, 0.5], max_seconds=math.inf)
    with pytest.warns(DeprecationWarning, match="max_seconds=0"):
        assert ks_test([3, 4, 5], [0.2, 0.3, 0.5], max_seconds=0) == a
    for v in (-1, float("nan")):
        with pytest.raises(ValueError, match="max_seconds"):
            ks_test([3, 4, 5], [0.2, 0.3, 0.5], max_seconds=v)


def test_method_names_of_the_paper():
    assert multinomial_test([3, 9, 8], [0.2, 0.3, 0.5]).method == "bypass"
    assert multinomial_test([3, 9, 8, 4, 6], [0.2] * 5).method == "mitm"
    assert multinomial_test([3, 9, 8], [0.2, 0.3, 0.5], method="dp").method == "dp"
    assert table_test([[3, 1], [1, 3]]).method == "bypass"
    assert table_test([[3, 1, 2, 4], [1, 3, 2, 1], [2, 2, 1, 3]]).method == "mitm"
    assert ks_test([3, 4, 5], [0.2, 0.3, 0.5]).method == "dp"
    assert mann_whitney_test([3, 4, 5], [5, 4, 3]).method == "mitm"


def test_mann_whitney_memory():
    x, y = [30, 25, 20, 15, 10, 5, 8, 12], [10, 15, 20, 25, 30, 35, 9, 11]
    exact = mann_whitney_test(x, y)
    small = mann_whitney_test(x, y, max_memory_gb=1e-6)
    assert exact.exact and not small.exact
    assert small.p_lower <= exact.pvalue <= small.p_upper
    assert mann_whitney_test(x, y, max_memory_gb=None).pvalue == exact.pvalue
    with pytest.raises(ValueError, match="max_memory_gb"):
        mann_whitney_test(x, y, max_memory_gb=0)
    assert barnard_test([[7, 12], [8, 3]]).method == "bypass"
    assert "not certified" in barnard_test([[7, 12], [8, 3]]).note


def test_deprecated_names_still_work():
    with pytest.warns(DeprecationWarning, match="multinomial_pvalue"):
        v = ec.multinomial_pvalue([3, 9, 8], [0.2, 0.3, 0.5])
    assert v == multinomial_test([3, 9, 8], [0.2, 0.3, 0.5]).pvalue
    with pytest.warns(DeprecationWarning):
        d = ec.multinomial_pvalue([3, 9, 8], [0.2, 0.3, 0.5], method="dp", full=True)
    assert set(d) >= {"pvalue", "p_lower", "p_upper", "exact", "method", "grid", "below_theta"}
    x, p = [12, 20, 25, 18, 5], [0.2] * 5
    with pytest.warns(DeprecationWarning, match="grid"):
        g = cvm_test(x, p, method="grid")
    assert g == cvm_test(x, p, method="binning")
    with pytest.warns(DeprecationWarning, match="grid"):
        g = watson_test(x, p, method="grid", cells=1e5)
    assert g == watson_test(x, p, method="binning", cells=1e5)


def test_testresult_is_not_a_pytest_class():
    assert TestResult.__test__ is False


# ---- certified bounds, warnings and time limits

def test_wide_interval_gives_a_warning():
    import random
    rng = random.Random(4)
    t = [[0] * 7 for _ in range(7)]
    for _ in range(400):
        t[rng.randrange(7)][rng.randrange(7)] += 1
    with pytest.warns(WideIntervalWarning, match="certified interval"):
        r = table_test(t, max_seconds=0.5)
    assert not r.exact and r.p_lower <= r.p_upper == r.pvalue and r.note


def test_default_call_stops_in_time():
    # B4 of the review: 74 GB with no limit; now about 1 s
    x = [20, 0] + [10] * 18
    t0 = time.perf_counter()
    r = multinomial_test(x, [1 / 20] * 20, stat="llr", max_seconds=5)
    assert time.perf_counter() - t0 < 10
    assert not r.exact and r.method == "dp" and r.p_lower <= r.p_upper
    assert r.p_upper - r.p_lower <= 1e-3 * r.p_upper


def test_time_limit_without_bounds_is_an_error():
    with pytest.raises(RuntimeError, match="max_seconds"):
        multinomial_test([20, 0] + [10] * 18, [1 / 20] * 20, method="mitm", max_seconds=0.2)
    with pytest.raises(RuntimeError, match="max_seconds"):
        ks_test([4_000_000, 3_000_000, 3_000_000], y=[3_000_000, 4_000_000, 3_000_000], max_seconds=0.01)


def test_mann_whitney_many_levels_has_bounds_in_time():
    t0 = time.perf_counter()
    r = mann_whitney_test([200] * 50, [200 + j % 3 for j in range(50)], max_seconds=1)
    assert time.perf_counter() - t0 < 5
    assert r.p_lower <= r.p_upper and r.method == "dp"


def test_watson_default_memory():
    # B14: the default grid is 1e7 cells (about 0.6 GB)
    assert inspect.signature(watson_test).parameters["cells"].default == 1e7
    r = watson_test([6, 7, 5, 8, 6, 4, 7, 6, 5, 8, 6, 5], [1 / 12] * 12)
    assert r.p_lower <= r.p_upper <= 1


# ---- new tests: one-sided Fisher, the G-test

def test_one_sided_fisher_against_scipy():
    stats = pytest.importorskip("scipy.stats")
    import random
    rng = random.Random(1)
    for _ in range(60):
        t = [[rng.randrange(15) for _ in range(2)] for _ in range(2)]
        for alt in ("less", "greater"):
            ref = stats.fisher_exact(t, alternative=alt).pvalue
            r = table_test(t, alternative=alt)
            assert r.pvalue == pytest.approx(ref, rel=1e-12, abs=1e-15)
            assert r.statistic == t[0][0]
    with pytest.raises(ValueError):
        table_test([[1, 2, 3], [4, 5, 6]], alternative="less")


def _tables(R, C):
    """All the tables with the row totals R and the column totals C."""
    r, c = len(R), len(C)
    def rec(i, left):
        if i == r - 1:
            if all(v >= 0 for v in left):
                yield [list(left)]
            return
        for row in itertools.product(*[range(min(R[i], v) + 1) for v in left]):
            if sum(row) == R[i]:
                for rest in rec(i + 1, [a - b for a, b in zip(left, row)]):
                    yield [list(row)] + rest
    yield from rec(0, list(C))


def _g(t):
    N = sum(map(sum, t))
    R = [sum(row) for row in t]
    C = [sum(col) for col in zip(*t)]
    return 2 * sum(v * math.log(v * N / (R[i] * C[j])) for i, row in enumerate(t)
                   for j, v in enumerate(row) if v > 0)


def _logp(t):
    N = sum(map(sum, t))
    R = [sum(row) for row in t]
    C = [sum(col) for col in zip(*t)]
    return (sum(math.lgamma(v + 1) for v in R + C) - math.lgamma(N + 1)
            - sum(math.lgamma(v + 1) for row in t for v in row))


@pytest.mark.parametrize("shape", [(2, 2), (2, 3), (2, 4), (3, 3), (3, 4)])
def test_g_test_against_enumeration(shape):
    import random
    rng = random.Random(sum(shape))
    for _ in range(6):
        t = [[rng.randrange(1, 6) for _ in range(shape[1])] for _ in range(shape[0])]
        R = [sum(row) for row in t]
        C = [sum(col) for col in zip(*t)]
        g0 = _g(t)
        ref = sum(math.exp(_logp(u)) for u in _tables(R, C) if _g(u) >= g0 - 1e-7 * max(g0, 1))
        r = table_test(t, "llr")
        assert r.statistic == pytest.approx(g0, rel=1e-12, abs=1e-12)
        assert r.pvalue == pytest.approx(ref, rel=1e-10)


# ---- Ctrl-C

LONG_CALLS = {
    "mann_whitney": "ec.mann_whitney_test([25] * 50, [25 + j % 3 for j in range(50)], max_seconds=None)",
    "multinomial": "ec.multinomial_test([1146, 612, 457, 393, 274, 259, 216, 199, 175], "
                   "[math.log10(1 + 1 / d) for d in range(1, 10)], method='dp', tol=1e-12, max_seconds=None)",
    "table": "ec.table_test(T, max_seconds=None)",
}
# B6 of the review: 31 s and a memory limit with no time limit
SETUP = ("import math, random\nrng = random.Random(4)\nT = [[0] * 7 for _ in range(7)]\n"
         "for _ in range(400):\n    T[rng.randrange(7)][rng.randrange(7)] += 1\n")


@pytest.mark.skipif(sys.platform == "win32", reason="SIGINT")
@pytest.mark.parametrize("name", sorted(LONG_CALLS))
def test_ctrl_c_stops_a_long_call(name):
    code = ("import sys, time, exactcounts as ec\n" + SETUP +
            "print('start', flush=True)\n"
            "t0 = time.time()\n"
            "try:\n"
            f"    {LONG_CALLS[name]}\n"
            "    print('ended', flush=True)\n"
            "except KeyboardInterrupt:\n"
            "    print('interrupted', flush=True)\n")
    proc = subprocess.Popen([sys.executable, "-c", code], stdout=subprocess.PIPE, text=True)
    assert proc.stdout.readline().strip() == "start"
    time.sleep(1.0)
    t0 = time.perf_counter()
    proc.send_signal(signal.SIGINT)
    out, _ = proc.communicate(timeout=30)
    elapsed = time.perf_counter() - t0
    assert out.strip() == "interrupted", out
    assert elapsed < 1.5, elapsed


# ---- reference cases, shared with the tests of the R package

REFERENCE = pathlib.Path(__file__).with_name("reference_cases.json")


def run_case(case):
    """The call of a case (the format of tools/make_reference_cases.py)."""
    f = getattr(ec, case["test"])
    kw = {"max_seconds": math.inf}
    for key in ("stat", "lam", "y", "method", "variant", "alternative", "pooled"):
        if key in case:
            kw[key] = case[key]
    if "table" in case:
        return f(case["table"], **kw)
    if "p" not in case:
        return f(case["x"], **kw)
    return f(case["x"], case["p"], **kw)


@pytest.mark.skipif(not REFERENCE.exists(), reason="no reference_cases.json")
def test_reference_cases():
    cases = json.loads(REFERENCE.read_text())
    assert len(cases) >= 20
    for case in cases:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", WideIntervalWarning)
            r = run_case(case)
        assert r.statistic == pytest.approx(case["statistic"], rel=1e-12, abs=1e-12), case
        assert r.pvalue == pytest.approx(case["pvalue"], rel=1e-10, abs=1e-14), case
        assert r.exact == case["exact"], case
