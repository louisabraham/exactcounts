"""One protocol for every test: cases, the tools that compute their p-values, and timing.

Protocol
--------
* A case is a family, a shape (k categories, or r x c), and a size n. The
  observation is a typical one under the null hypothesis: of 9 draws under
  the null, the one with the median statistic (so p is near 0.5). Seeds are
  fixed, so every tool gets the same observation.
* One call of a tool runs in its own process (a forked child for Python, an
  Rscript process for R) and is stopped after CALL_LIMIT seconds.
* Time of a call: if the first call takes more than 0.5 s, its time; else the
  call is repeated r times with r doubled until the r calls take 0.2 s, and
  the time is the median of 3 such means. R tools are timed inside R
  (proc.time), so the R start-up time is not counted, but the R call overhead
  is.
* "Existing tool": the exact tool that an analyst uses today for the test. For
  the Mann-Whitney test there are two, wilcox.test and coin::wilcox_test
  (algorithm "shift"): both are timed, and the faster one is kept.
"""
from __future__ import annotations

import math
import multiprocessing as mp
import os
import subprocess
import time
import zlib

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
RLIB = os.environ.get("R_LIBS_USER") or os.path.join(HERE, "_rlib")
CALL_LIMIT = 10.0

# ------------------------------------------------------------------ cases
FAMILIES = {
    # family: (test, existing tool)
    "gof": ("multinomial goodness of fit, Pearson X^2", "ExactMultinom"),
    "t2k": ("2 x k table, Fisher-Freeman-Halton", "fisher.test"),
    "rxc": ("r x c table, Fisher-Freeman-Halton", "fisher.test"),
    "ranks": ("Mann-Whitney with ties", "wilcox.test exact or coin::wilcox_test, the faster one"),
    "ks1": ("Kolmogorov-Smirnov, one sample", "KSgeneral"),
    "ks2": ("Kolmogorov-Smirnov, two samples", "ks.test exact"),
    "barnard": ("Barnard 2 x 2", "scipy barnard_exact"),
}


def null_probs(k):
    p = 1.0 + np.arange(k) / k
    return p / p.sum()


def _x2(t):
    t = np.asarray(t, float)
    e = t.sum(1, keepdims=True) * t.sum(0, keepdims=True) / t.sum()
    m = e > 0
    return float(((t - e)[m] ** 2 / e[m]).sum())


def make_case(family, shape, n, seed=0):
    """The observation of a case: a dict with the data of the test."""
    rng = np.random.default_rng([zlib.crc32(family.encode()), *np.atleast_1d(shape).tolist(), n, seed])
    draws = []
    for _ in range(9):
        if family in ("gof", "ks1"):
            k = shape
            p = null_probs(k)
            x = rng.multinomial(n, p)
            s = float(((x - n * p) ** 2 / (n * p)).sum()) if family == "gof" else \
                float(np.abs(np.cumsum(x) - n * np.cumsum(p)).max())
            draws.append((s, dict(x=x.tolist(), p=p.tolist())))
        elif family in ("t2k", "ks2", "ranks"):
            k = shape
            p = null_probs(k)
            n1 = n // 2
            x, y = rng.multinomial(n1, p), rng.multinomial(n - n1, p)
            if family == "t2k":
                s = _x2([x, y])
            elif family == "ks2":
                s = float(np.abs(np.cumsum(x) / max(n1, 1) - np.cumsum(y) / max(n - n1, 1)).max())
            else:  # rank sum of sample 1 against its mean
                mid = np.cumsum(x + y) - (x + y - 1) / 2.0
                s = abs(float((x * mid).sum()) - n1 * (n + 1) / 2.0)
            draws.append((s, dict(x=x.tolist(), y=y.tolist())))
        elif family == "rxc":
            r, c = shape
            p = null_probs(c)
            sizes = [n // r + (i < n % r) for i in range(r)]
            t = [rng.multinomial(m, p).tolist() for m in sizes]
            draws.append((_x2(t), dict(table=t)))
        elif family == "barnard":
            n1 = n // 2
            a, b = rng.binomial(n1, 0.3), rng.binomial(n - n1, 0.3)
            t = [[int(a), int(b)], [int(n1 - a), int(n - n1 - b)]]
            draws.append((_x2(t), dict(table=t)))
        else:
            raise ValueError(family)
    draws.sort(key=lambda d: d[0])
    return draws[4][1]


# ------------------------------------------------------------------ Python tools
def _ours(family, case):
    """Our test with no time limit of its own (max_seconds=None): the protocol stops the call
    after CALL_LIMIT seconds, as for the other tools. A result that is not exact (or numerically
    exact) is a failure: since 2026-12-17 the default limit of 60 s can return certified bounds."""
    import exactcounts as ec
    if family == "gof":
        r = ec.multinomial_test(case["x"], case["p"], "chisq", max_seconds=None)
    elif family in ("t2k", "rxc"):
        # the memory budgets of the search of tables (about 2 GB) are raised to about
        # 8 GB, so that the time is the limit (paper, Section 5.1)
        from exactcounts import _core
        _core._set_table_budgets(1.2e8, 2e9, 1.2e8)
        t = [case["x"], case["y"]] if family == "t2k" else case["table"]
        r = ec.table_test(t, "prob", max_seconds=None)
    elif family == "ranks":
        # the memory budget of the dynamic programming (default 1 GB) is raised, so
        # that the time is the limit, as for the other tools (paper, Section 5.1)
        r = ec.mann_whitney_test(case["x"], case["y"], max_seconds=None, max_memory_gb=8)
    elif family == "ks1":
        r = ec.ks_test(case["x"], case["p"], max_seconds=None)
    elif family == "ks2":
        r = ec.ks_test(case["x"], y=case["y"], max_seconds=None)
    elif family == "barnard":
        r = ec.barnard_test(case["table"], max_seconds=None)
    else:
        raise ValueError(family)
    if not r.exact:
        raise RuntimeError(f"not exact ({r.method}): {r.note}")
    return r.pvalue


def _scipy_barnard(case):
    from scipy.stats import barnard_exact
    return barnard_exact(case["table"]).pvalue


def _timed(f):
    t0 = time.perf_counter()
    v = f()
    t = time.perf_counter() - t0
    if t > 0.5:
        return v, t
    r = 1
    while True:
        t0 = time.perf_counter()
        for _ in range(r):
            f()
        el = time.perf_counter() - t0
        if el >= 0.2:
            break
        r *= 2
    m = []
    for _ in range(3):
        t0 = time.perf_counter()
        for _ in range(r):
            f()
        m.append((time.perf_counter() - t0) / r)
    return v, float(np.median(m))


def _child(conn, fn, args):
    try:
        conn.send(("ok",) + _timed(lambda: fn(*args)))
    except Exception as e:  # noqa: BLE001
        conn.send(("error", repr(e)[:200], None))
    conn.close()


def run_python(fn, args, limit=CALL_LIMIT):
    ctx = mp.get_context("fork")
    a, b = ctx.Pipe(False)
    proc = ctx.Process(target=_child, args=(b, fn, args))
    proc.start()
    if a.poll(limit):
        st, v, t = a.recv()
        proc.join()
        return dict(status=st, p=v if st == "ok" else None, t=t, msg=None if st == "ok" else v)
    proc.kill()
    proc.join()
    return dict(status="timeout", p=None, t=None)


# ------------------------------------------------------------------ R tools
R_BENCH = r"""
bench <- function(f) {
  t0 <- proc.time()[["elapsed"]]; v <- f(); t1 <- proc.time()[["elapsed"]] - t0
  if (t1 > 0.5) return(c(v, t1))
  r <- 1
  repeat { t0 <- proc.time()[["elapsed"]]; for (i in 1:r) f(); el <- proc.time()[["elapsed"]] - t0
           if (el >= 0.2) break; r <- r * 2 }
  m <- numeric(3)
  for (j in 1:3) { t0 <- proc.time()[["elapsed"]]; for (i in 1:r) f(); m[j] <- (proc.time()[["elapsed"]] - t0) / r }
  c(v, median(m))
}
"""


def _rvec(v):
    return "c(" + ",".join(repr(float(a)) if isinstance(a, float) else str(int(a)) for a in v) + ")"


def r_expr(family, case):
    """(setup, expression) of the existing R tool for a case."""
    lib = f'.libPaths(c("{RLIB}", .libPaths()))\n'
    if family == "ranks-coin":  # p = twice the smaller tail, as wilcox.test
        k = len(case["x"])
        return (lib + f"suppressMessages(library(coin)); u <- rep(1:{k}, {_rvec(case['x'])}); v <- rep(1:{k}, {_rvec(case['y'])})",
                "{ w <- wilcox_test(c(u, v) ~ factor(rep(1:2, c(length(u), length(v)))), "
                "distribution = exact(algorithm = 'shift')); s <- statistic(w); lo <- pperm(w, s); "
                "min(1, 2 * min(lo, 1 - lo + dperm(w, s))) }")
    if family == "gof":
        return (lib + f"suppressMessages(library(ExactMultinom)); x <- {_rvec(case['x'])}; p <- {_rvec(case['p'])}",
                f'multinom.test(x, p, stat = "Chisq", method = "exact", theta = 0, timelimit = {CALL_LIMIT:.0f})$pvals_ex[2]')  # (Prob, Chisq, LLR)
    if family in ("t2k", "rxc"):
        t = [case["x"], case["y"]] if family == "t2k" else case["table"]
        m = "rbind(" + ",".join(_rvec(r) for r in t) + ")"
        # the smallest workspace of 2e5 .. 2e9 that works, chosen once before the timing
        return (f"m <- {m}\nws <- NA; for (w in c(2e5, 2e6, 2e7, 2e8, 2e9)) "
                "{ ok <- tryCatch({ fisher.test(m, workspace = w); TRUE }, error = function(e) FALSE); if (ok) { ws <- w; break } }\n"
                "if (is.na(ws)) stop('fisher.test fails at workspace 2e9')",
                "fisher.test(m, workspace = ws)$p.value")
    if family == "ranks":
        k = len(case["x"])
        return (f"u <- rep(1:{k}, {_rvec(case['x'])}); v <- rep(1:{k}, {_rvec(case['y'])})",
                "{ w <- FALSE; r <- withCallingHandlers(wilcox.test(u, v, exact = TRUE)$p.value, "
                "warning = function(e) { w <<- TRUE; invokeRestart('muffleWarning') }); "
                "if (w) stop('no exact p-value with ties'); r }")
    if family == "ks1":
        k = len(case["x"])
        return (lib + f"suppressMessages(library(KSgeneral)); s <- rep(1:{k}, {_rvec(case['x'])}); "
                f"F <- stepfun(1:{k}, c(0, pmin(cumsum({_rvec(case['p'])}), 1)))",
                "KSgeneral::disc_ks_test(s, F, exact = TRUE)$p.value")
    if family == "ks2":
        k = len(case["x"])
        return (f"u <- rep(1:{k}, {_rvec(case['x'])}); v <- rep(1:{k}, {_rvec(case['y'])})",
                "suppressWarnings(stats::ks.test(u, v, exact = TRUE)$p.value)")
    raise ValueError(family)


def run_r(setup, expr, limit=CALL_LIMIT):
    code = setup + "\n" + R_BENCH + f"""
setTimeLimit(elapsed = {limit:.0f})
res <- tryCatch(paste("OK", paste(sprintf("%.17g", bench(function() ({expr}))), collapse = " ")),
                error = function(e) paste("ERR", gsub("[ \\n]", "_", conditionMessage(e))))
setTimeLimit()
cat(res, "\\n")"""
    try:
        o = subprocess.run(["Rscript", "--vanilla", "-e", code], capture_output=True, text=True,
                           timeout=limit + 5)
    except subprocess.TimeoutExpired:
        return dict(status="timeout", p=None, t=None)
    w = o.stdout.split()
    if not w:
        return dict(status="error", p=None, t=None, msg=(o.stderr.strip().splitlines() or [""])[-1][:200])
    if w[0] == "ERR":
        msg = " ".join(w[1:]).replace("_", " ")
        st = "timeout" if ("time limit" in msg or "elapsed" in msg) else "error"
        return dict(status=st, p=None, t=None, msg=msg[:200])
    p, t = float(w[1]), float(w[2])
    if not math.isfinite(p) or p < 0 or p > 1:
        return dict(status="wrong", p=p, t=t)
    return dict(status="ok", p=p, t=t)


def run_tool(family, tool, case, limit=CALL_LIMIT):
    """tool: "ours" or "existing". Returns dict(status, p, t)."""
    if tool == "ours":
        return run_python(_ours, (family, case), limit)
    if family == "barnard":
        return run_python(_scipy_barnard, (case,), limit)
    if family == "ranks":
        a, b = (dict(run_r(*r_expr(f, case), limit=limit), name=n) for f, n in (("ranks", "wilcox.test"), ("ranks-coin", "coin")))
        ok = [r for r in (a, b) if r["status"] == "ok"]
        return min(ok, key=lambda r: r["t"]) if ok else b
    return run_r(*r_expr(family, case), limit=limit)
