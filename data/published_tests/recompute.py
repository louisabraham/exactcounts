#!/usr/bin/env python3
"""Rebuild published_tests.csv / .json from the input records.

Every computed column (approximate p, exact p, statistic, times, status of the
existing exact tools, decisions, consistency checks) is recomputed from the
counts in inputs/*.csv.

Usage
-----
  python3 recompute.py                       # recompute all rows in inputs/
  python3 recompute.py --reuse               # reuse rows whose inputs did not change
  python3 recompute.py --add FOLDER [--audit NAME]
        # copy every schema-conforming CSV of FOLDER to inputs/<audit>.csv,
        # then recompute (with --reuse for the rows already done)
  options: --jobs N (parallel rows, each one thread), --no-existing (skip R),
           --timeout S (wall limit for one timing run of a tool after its first call, default 900),
           --row-timeout S (wall limit per row, default 900)
Every single call of every tool (ours, R fisher.test, ExactMultinom, wilcox.test,
dgof) is stopped after LIMIT = 60 s; it is then recorded as "timeout > 60 s",
with time = 60 and no p-value.

Tools (see README.md): ours = the package exactcounts (pip install -e python);
existing = R fisher.test, ExactMultinom, wilcox.test or coin (the faster one), KSgeneral, ks.test, and
SciPy's barnard_exact / boschloo_exact; approximations from SciPy and R dgof.
R libraries: R_LIBS_USER, or EXACTMULTINOM_LIB and DGOF_LIB (default:
experiments/_rlib of the repository).
"""
import argparse, csv, glob, hashlib, itertools, json, math, os, re, shutil, statistics, subprocess, sys, time

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[_v] = "1"

import numpy as np
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
import exactcounts as ec  # noqa: E402
RLIB = os.environ.get("R_LIBS_USER") or os.path.join(REPO, "experiments", "_rlib")
EM_LIB = os.environ.get("EXACTMULTINOM_LIB", RLIB)
DGOF_LIB = os.environ.get("DGOF_LIB", RLIB)
sys.path.insert(0, os.path.join(HERE, "tools"))   # dp.py, maxz.py: two special cases below

R_VERSION = "R " + (subprocess.run(["Rscript", "-e", "cat(format(getRversion()))"], capture_output=True, text=True).stdout.strip() or "?")
AUDIT_ORDER = ["random_pmc", "genetics", "ecology", "medicine", "economics", "genetics_h", "medicine_h", "ecology_h", "psych_h", "econ_h", "vetagri_h", "dentsport_h", "infeasible", "ext_large", "ext_smallp", "ext_ordinal", "other_algorithms", "ks_h", "cvm_h", "digits_h", "rxc_h", "ranks_h", "ks_econ"]
REQUIRED = ["id", "doi", "test_family", "counts", "reported_p"]
INPUT_COLS = ["id", "audit", "field", "doi", "citation", "journal", "year", "test_family",
              "test_reported", "software_reported", "method_reported", "in_paper", "counts",
              "null_probs", "power_params", "test_params", "exact_stat", "alternative", "alpha",
              "reported_statistic", "reported_p", "reported_significant", "data_source", "reconstruction_note",
              "reporting_error_manual", "reporting_error_note", "notes"]
# columns of rows without public counts (counts_public = false): size and method only
SIZE_COLS = ["counts_public", "k_paper", "r_paper", "n_paper", "n_tests_same_size", "why_not_exact", "data_availability"]
HASH_COLS = list(INPUT_COLS)
# the words of the paper that state the method of the test, and where they are (not hashed: no effect on the
# computed columns)
QUOTE_COLS = ["method_quote", "method_quote_location"]
# "true" when the paper tests paired data (the same units counted twice) as independent groups; "true" when the
# counts are not all printed as counts (counts_rebuilt: rebuilt from percentages, rates or a statistic): such rows are
# not checked against the printed values (not hashed)
MARK_COLS = ["paired", "counts_rebuilt"]
INPUT_COLS = INPUT_COLS + SIZE_COLS + QUOTE_COLS + MARK_COLS
COMPUTED_COLS = ["k", "r", "n", "statistic_name", "statistic_recomputed", "approx_p", "approx_method",
                 "exact_p", "exact_stat_used", "exact_method", "exact_status", "bound_p", "exact_over_approx", "time_ours_s",
                 "existing_exact_tool", "existing_exact_p", "existing_exact_status", "time_existing_exact_s",
                 "existing_exact_setting", "speedup_existing_over_ours", "decision_reported",
                 "decision_at_reported_alpha_approx", "decision_exact", "decision_change",
                 "reported_vs_exact_change", "decision_change_cause", "statistic_check", "p_check",
                 "reporting_error", "reporting_error_class", "extra", "input_hash", "computed_at"]
OUT_COLS = ["id", "audit", "field", "doi", "citation", "journal", "year", "test_family", "test_reported",
            "software_reported", "method_reported", "method_quote", "method_quote_location", "paired", "in_paper", "counts_public", "k", "r", "n", "n_tests_same_size",
            "why_not_exact", "data_availability", "counts", "null_probs", "power_params", "test_params",
            "alternative", "alpha", "reported_statistic", "reported_p", "reported_significant", "data_source", "reconstruction_note",
            "counts_rebuilt", "statistic_name", "statistic_recomputed", "approx_p", "approx_method", "exact_p", "exact_stat_used",
            "exact_method", "exact_status", "bound_p", "exact_over_approx", "time_ours_s", "existing_exact_tool", "existing_exact_p",
            "existing_exact_status", "time_existing_exact_s", "existing_exact_setting", "speedup_existing_over_ours",
            "decision_reported", "decision_at_reported_alpha_approx", "decision_exact", "decision_change",
            "reported_vs_exact_change", "decision_change_cause", "statistic_check", "p_check", "reporting_error",
            "reporting_error_class", "reporting_error_note", "notes", "extra", "input_hash", "computed_at"]
ARGS = None

# --------------------------------------------------------------- timing protocol
LIMIT = 60.0       # no single call of any tool may run longer than this (seconds)
LONG_CALL = 10.0   # calls of at least this many seconds are measured once
BLOCK = 0.2        # one measurement lasts at least this long
NMEAS = 5          # median over this many measurements
TIMEOUT_STATUS = "timeout > 60 s"


class CallTimeout(Exception):
    pass


def limited(f, lim=None):
    """Run f() once in a forked child; kill it after lim seconds. Returns (value, seconds)."""
    import multiprocessing as mp
    lim = lim or LIMIT
    ctx = mp.get_context("fork"); a, b = ctx.Pipe(False)

    def target():
        t0 = time.perf_counter()
        try:
            v = f()
        except Exception as e:
            b.send(("__ERR__", f"{type(e).__name__}: {e}"[:150])); return
        b.send((v, time.perf_counter() - t0))
    p = ctx.Process(target=target); p.start(); b.close()
    if a.poll(lim):
        try:
            v, t = a.recv()
        except EOFError:
            p.join(); raise RuntimeError(f"child exit code {p.exitcode}")
        p.join()
        if isinstance(v, str) and v == "__ERR__": raise RuntimeError(t)
        return v, t
    p.kill(); p.join()
    raise CallTimeout()


def time_py(f):
    """Return (value, seconds per call, how) with the protocol of README.md.
    The first call runs under the LIMIT; raises CallTimeout."""
    v, t1 = limited(f)
    if t1 >= LONG_CALL:
        return v, t1, "single call"
    r = max(1, math.ceil(BLOCK / max(t1, 1e-9)))
    meas = []
    for _ in range(NMEAS):
        t0 = time.perf_counter()
        for _ in range(r): f()
        meas.append((time.perf_counter() - t0) / r)
    return v, statistics.median(meas), f"median of {NMEAS} x mean of {r}"


def run(cmd, timeout=None):
    return subprocess.run(cmd, capture_output=True, text=True, timeout=timeout or ARGS.timeout)


def time_bin(cmd_fn, ti=-1):
    """Binaries print 'p ... seconds' and time internally (min over reps).
    Protocol: one warm-up call (killed after LIMIT s), then NMEAS runs with reps r; median."""
    try:
        o = run(cmd_fn(1), timeout=LIMIT).stdout.split()
    except subprocess.TimeoutExpired:
        raise CallTimeout()
    t1 = float(o[ti]) if len(o) >= 2 else float("nan")
    first = o
    if t1 >= LONG_CALL:
        return first, t1, "single call"
    r = max(1, math.ceil(BLOCK / max(t1, 1e-9)))
    meas = []
    for _ in range(NMEAS):
        o = run(cmd_fn(r)).stdout.split(); meas.append(float(o[ti]))
    return first, statistics.median(meas), f"median of {NMEAS} x min of {r} (binary internal timer)"


R_BENCH = r"""
bench <- function(f) {
  r <- 1
  repeat { t0 <- proc.time()[["elapsed"]]; for (i in 1:r) f(); el <- proc.time()[["elapsed"]] - t0
           if (el >= 0.2) break; r <- r * 2 }
  m <- numeric(5)
  for (j in 1:5) { t0 <- proc.time()[["elapsed"]]; for (i in 1:r) f(); m[j] <- (proc.time()[["elapsed"]] - t0) / r }
  list(t=median(m), how=sprintf("median of 5 x mean of %d", r))
}
"""
R_ERR = 'function(e) paste("ERR", gsub(" ", "_", gsub("\\n", " ", conditionMessage(e), fixed = TRUE), fixed = TRUE))'


def r_call(setup, expr):
    """Call an R expression once under the LIMIT (R setTimeLimit, and the process is
    killed after LIMIT + 5 s), then time it with bench() if the call took < LONG_CALL s.
    Returns dict(status=ok|timeout|error, v=[numbers], t, how, msg)."""
    code1 = setup + f"""
setTimeLimit(elapsed = {LIMIT:.0f})
t0 <- proc.time()[["elapsed"]]
res <- tryCatch({{ v <- ({expr}); sprintf("OK %.6g %s", proc.time()[["elapsed"]] - t0, paste(sprintf("%.17g", v), collapse = " ")) }}, error = {R_ERR})
setTimeLimit()
cat(res, "\n")"""
    try:
        o = run(["Rscript", "--vanilla", "-e", code1], timeout=LIMIT + 5)
    except subprocess.TimeoutExpired:
        return dict(status="timeout", t=LIMIT)
    v = o.stdout.split()
    if not v:
        return dict(status="error", msg=(o.stderr.strip().splitlines() or [""])[-1][:150])
    if v[0] == "ERR":
        msg = " ".join(v[1:]).replace("_", " ")
        if "time limit" in msg or "timed out" in msg: return dict(status="timeout", t=LIMIT, msg=msg)
        return dict(status="error", msg=msg[:150])
    t1 = float(v[1]); vals = [float(a) for a in v[2:]]
    if t1 >= LONG_CALL:
        return dict(status="ok", v=vals, t=t1, how="single call")
    code2 = R_BENCH + setup + f"""
b <- bench(function() ({expr})); cat(sprintf("%.6g", b$t), gsub(" ", "_", b$how), "\n")"""
    w = run(["Rscript", "--vanilla", "-e", code2]).stdout.split()
    return dict(status="ok", v=vals, t=float(w[0]), how=w[1].replace("_", " "))

# --------------------------------------------------------------- helpers


def fnum(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def parse_reported_p(s):
    """('=', x) / ('<', x) / ('>', x) / None from a reported p text."""
    if not s: return None
    t = s.replace("−", "-").replace("·", ".").replace("E", "e").replace(" ", "").replace("p", "").replace("P", "")
    t = re.sub(r"(\d),(\d)", r"\1.\2", t)   # a decimal comma ("0,241"); p-values have no thousands separator
    t = re.sub(r"\(.*?\)", "", t)
    m = re.match(r"^(power)?([<>=≤≥]*)(\d*\.?\d+(?:e-?\d+)?)(%)?", t.lower().replace("power", ""))
    if not m: return None
    op = m.group(2) or "="
    op = {"≤": "<", "≥": ">", "<=": "<", ">=": ">", "==": "="}.get(op, op)
    v = float(m.group(3)) / (100 if m.group(4) else 1)
    return op, v, m.group(3)


def decimals(txt):
    if "e" in txt.lower(): return None
    return len(txt.split(".")[1]) if "." in txt else 0


def p_consistent(rp, cands, method):
    """True if the reported p agrees with one of the recomputed values."""
    op, v, txt = rp
    cands = [c for c in cands if c is not None and not math.isnan(c)]
    if not cands: return None
    d = decimals(txt)
    half = 0.5 * 10 ** (-d) if d is not None else 0.0
    if op == "<": return any(c < v + half + 1e-15 for c in cands)
    if op == ">": return any(c > v - half - 1e-15 for c in cands)
    tol = 0.5 * 10 ** (-d) if d is not None else 0.0
    mc = 0.01 if method == "monte_carlo" else 0.0
    return any(abs(c - v) <= tol + mc + 1e-12 or (v > 0 and abs(c / v - 1) <= 0.05) for c in cands)


STAT_LABELS = {"x2": "X2", "χ2": "X2", "χ²": "X2", "chi2": "X2", "chi-square": "X2", "chi square": "X2", "chi-squared": "X2",
               "chi-square value": "X2", "chi": "X2", "pearson chi-square": "X2", "pearson χ2": "X2", "pearson's χ2": "X2",
               "pearson's chi-square": "X2", "g": "G", "u": "U", "d": "D", "z": "Z", "ad": "A2", "a2": "A2", "w2": "W2"}


def strip_parens(t):
    return re.sub(r"\([^)]*\)", "", t or "")


def stat_label(rs):
    """Normalized label of a printed statistic ('χ2(1, N = 80) = 4.2' -> 'X2'), or None."""
    t = strip_parens(rs)
    if "=" not in t:
        return None
    lab = re.sub(r"\s+", " ", t.split("=")[0].strip().lower()).replace("’", "'")
    return STAT_LABELS.get(lab)


def stat_consistent(rs, val):
    t = strip_parens(rs).replace("·", ".")   # a middle dot as the decimal point
    m = re.search(r"=\s*(-?\d{1,3}(?:,\d{3})+\.\d+)", t)   # thousands commas and a decimal point ("3,418.558")
    cands = [m.group(1).replace(",", "")] if m else []
    m = None if cands else re.search(r"=\s*(-?\d+,\d+)(?![\d.])", t)   # decimal comma ("3,856"): read as 3.856 and as 3856
    cands = cands or ([m.group(1).replace(",", "."), m.group(1).replace(",", "")] if m else [])
    m = re.search(r"=\s*(-?\d*\.?\d+)", t)
    if not cands and m: cands = [m.group(1)]
    if not cands or val is None: return None
    for c in cands:
        v = float(c); d = decimals(c)
        tol = max(0.5 * 10 ** (-d) if d is not None else 0, 0.01 * abs(val))
        if abs(v - val) <= tol + 1e-9: return True
    return False


def ints(x): return [int(a) for a in x]

# --------------------------------------------------------------- existing exact tools (R)


def r_fisher(x, y):
    return r_fisher_rows([x, y])


def r_fisher_rows(rows):
    setup = "m <- rbind(" + ", ".join("c(" + ",".join(str(int(v)) for v in rw) + ")" for rw in rows) + ")"
    last = ""
    for ws in ("2e5", "2e6", "2e7", "2e8", "2e9"):
        o = r_call(setup, f"fisher.test(m, workspace = {ws})$p.value")
        if o["status"] == "ok":
            return dict(p=o["v"][0], t=o["t"], status="ok",
                        setting=f"workspace={ws} (smallest of 2e5..2e9 that works); {o['how']}")
        if o["status"] == "timeout":
            return dict(p=None, t=LIMIT, status=TIMEOUT_STATUS, setting=f"workspace={ws}; call stopped at {LIMIT:.0f} s")
        last = o.get("msg", "")
    return dict(p=None, t=None, status="failed at workspace 2e9: " + last[:120], setting="workspace up to 2e9")


def r_exactmultinom(x, p, stat):
    rs = {"prob": "Prob", "chisq": "Chisq", "llr": "LLR"}[stat]
    setup = f"""suppressMessages(library(ExactMultinom, lib.loc = "{EM_LIB}"))
x <- c({','.join(map(str, x))}); p <- c({','.join(repr(float(a)) for a in p)}); p <- p / sum(p)"""
    o = r_call(setup, f'multinom.test(x, p, stat = "{rs}", method = "exact", theta = 0, timelimit = {LIMIT:.0f})$pvals_ex')
    sett = f"theta=0, timelimit={LIMIT:.0f}, stat={rs}"
    if o["status"] == "timeout":
        return dict(p=None, t=LIMIT, status=TIMEOUT_STATUS, setting=sett)
    if o["status"] != "ok":
        return dict(p=None, t=None, status="failed: " + o.get("msg", ""), setting=sett)
    pv = dict(zip(("prob", "chisq", "llr"), o["v"]))
    return dict(p=pv[stat], t=o["t"], status="ok", all=pv, setting=f"{sett}; {o['how']}")


def r_wilcox(x, y):
    a = ",".join(f"rep({i},{c})" for i, c in enumerate(x) if c)
    b = ",".join(f"rep({i},{c})" for i, c in enumerate(y) if c)
    setup = f"a <- c({a}); b <- c({b})"
    expr = ('{ w <- 0; v <- withCallingHandlers(wilcox.test(a, b, exact = TRUE)$p.value, '
            'warning = function(e) { w <<- 1; invokeRestart("muffleWarning") }); c(v, w) }')
    o = r_call(setup, expr)
    sett = f"wilcox.test(exact=TRUE), {R_VERSION}"
    if o["status"] == "timeout":
        return dict(p=None, t=LIMIT, status=TIMEOUT_STATUS, setting=sett)
    if o["status"] != "ok":
        return dict(p=None, t=None, status="failed: " + o.get("msg", ""), setting=sett)
    if o["v"][1] != 0:
        return dict(p=None, t=None, status=f"failed: no exact p with ties (warning); returns normal approximation {o['v'][0]:.4g}", setting=sett)
    return dict(p=o["v"][0], t=o["t"], status="ok", setting=f"{sett}; {o['how']}")


def r_coin(x, y):
    """coin::wilcox_test, algorithm "shift"; p = twice the smaller tail, as wilcox.test."""
    a = ",".join(f"rep({i},{c})" for i, c in enumerate(x) if c)
    b = ",".join(f"rep({i},{c})" for i, c in enumerate(y) if c)
    setup = f'suppressMessages(library(coin, lib.loc = c("{RLIB}", .libPaths()))); a <- c({a}); b <- c({b})'
    expr = ('{ w <- wilcox_test(c(a, b) ~ factor(rep(1:2, c(length(a), length(b)))), distribution = exact(algorithm = "shift")); '
            's <- statistic(w); lo <- pperm(w, s); min(1, 2 * min(lo, 1 - lo + dperm(w, s))) }')
    o = r_call(setup, expr)
    sett = "coin::wilcox_test 1.4.6, exact(algorithm='shift')"
    if o["status"] == "timeout":
        return dict(p=None, t=LIMIT, status=TIMEOUT_STATUS, setting=sett)
    if o["status"] != "ok":
        return dict(p=None, t=None, status="failed: " + o.get("msg", ""), setting=sett)
    return dict(p=o["v"][0], t=o["t"], status="ok", setting=f"{sett}; {o['how']}")


def r_rank_test(x, y):
    """The faster of the two exact tools of R: (tool, result). The p-value is that of wilcox.test when
    it finishes (coin gives the upper tail as 1 - lower tail, without relative precision)."""
    w, c = r_wilcox(x, y), r_coin(x, y)
    if w["status"] == "ok" and (c["status"] != "ok" or w["t"] <= c["t"]):
        return "R wilcox.test(exact=TRUE)", w
    if c["status"] == "ok" and w["status"] == "ok":
        c["p"] = w["p"]
    return ("R coin::wilcox_test(exact, shift)", c) if c["status"] == "ok" else ("R wilcox.test(exact=TRUE)", w)


def r_dgof_ks(x, p):
    setup = f"""suppressMessages(library(dgof, lib.loc = "{DGOF_LIB}"))
x <- c({','.join(map(str, x))}); p <- c({','.join(repr(float(a)) for a in p)}); p <- p / sum(p)
z <- rep(seq_along(x), x); Fn <- stepfun(seq_along(p), c(0, cumsum(p)))"""
    o = r_call(setup, "dgof::ks.test(z, Fn, exact = TRUE)$p.value")
    sett = "dgof::ks.test(exact=TRUE)"
    if o["status"] == "timeout":
        return dict(p=None, t=LIMIT, status=TIMEOUT_STATUS, setting=sett)
    if o["status"] != "ok":
        return dict(p=None, t=None, status="failed: " + o.get("msg", ""), setting=sett)
    return dict(p=o["v"][0], t=o["t"], status="ok", setting=f"{sett}; {o['how']}")

def r_ksgeneral(x, p):
    setup = f"""suppressMessages(library(KSgeneral, lib.loc = "{DGOF_LIB}"))
x <- c({','.join(map(str, x))}); p <- c({','.join(repr(float(a)) for a in p)}); p <- p / sum(p)
z <- rep(seq_along(x), x); Fn <- stepfun(seq_along(p), c(0, pmin(cumsum(p), 1)))"""
    o = r_call(setup, "KSgeneral::disc_ks_test(z, Fn, exact = TRUE)$p.value")
    sett = "KSgeneral::disc_ks_test(exact=TRUE)"
    if o["status"] == "timeout":
        return dict(p=None, t=LIMIT, status=TIMEOUT_STATUS, setting=sett)
    if o["status"] != "ok":
        return dict(p=None, t=None, status="failed: " + o.get("msg", ""), setting=sett)
    return dict(p=o["v"][0], t=o["t"], status="ok", setting=f"{sett}; {o['how']}")


def r_ks2(x, y):
    setup = f"""u <- rep(seq_along(c({','.join(map(str, x))})), c({','.join(map(str, x))})); v <- rep(seq_along(c({','.join(map(str, y))})), c({','.join(map(str, y))}))"""
    o = r_call(setup, "suppressWarnings(stats::ks.test(u, v, exact = TRUE)$p.value)")
    sett = "stats::ks.test(exact=TRUE)"
    if o["status"] == "timeout":
        return dict(p=None, t=LIMIT, status=TIMEOUT_STATUS, setting=sett)
    if o["status"] != "ok":
        return dict(p=None, t=None, status="failed: " + o.get("msg", ""), setting=sett)
    return dict(p=o["v"][0], t=o["t"], status="ok", setting=f"{sett}; {o['how']}")

# --------------------------------------------------------------- per-family computations


def fl(v): return None if v is None else float(v)


def ours_py(f):
    """Our exact computation under the protocol and the LIMIT -> (value, s, how, status)."""
    try:
        v, t, how = time_py(f); return v, t, how, "ok"
    except CallTimeout:
        return None, LIMIT, f"stopped at {LIMIT:.0f} s", TIMEOUT_STATUS
    except RuntimeError as e:
        return None, None, "", f"failed: {e}"


def ours_bin(cmd_fn, ti=-1, pi=0):
    try:
        o, t, how = time_bin(cmd_fn, ti); return float(o[pi]), t, how, "ok"
    except CallTimeout:
        return None, LIMIT, f"stopped at {LIMIT:.0f} s", TIMEOUT_STATUS
    except (IndexError, ValueError) as e:
        return None, None, "", f"failed: no output ({type(e).__name__})"


def lim_val(f):
    """One extra value under the LIMIT (None if stopped)."""
    try:
        return float(limited(f)[0])
    except (CallTimeout, RuntimeError):
        return None


def bin_val(cmd, pi=0):
    try:
        return float(run(cmd, timeout=LIMIT).stdout.split()[pi])
    except subprocess.TimeoutExpired:
        return None



def table_p(T, stat):
    """Exact p of exactcounts.table_test; a certified bound only (memory limit) is a failure."""
    res = ec.table_test(T, stat, max_seconds=math.inf)
    if not res.exact:
        raise RuntimeError(f"no exact p (memory limit); certified bound [{res.p_lower:.3g}, {res.p_upper:.3g}]")
    return res.pvalue



def table_bounds(T, stat, out, extra):
    """After a stopped exact search: certified bounds of exactcounts.table_test(max_seconds=LIMIT)."""
    try:
        res = limited(lambda: ec.table_test(T, stat, max_seconds=LIMIT), lim=LIMIT + 15)[0]
    except CallTimeout:
        extra["bound_method"] = "bound also stopped"; return
    except RuntimeError as e:
        extra["bound_method"] = f"bound failed: {e}"; return
    if res.exact:   # the search finished within the limit this time
        extra["bound_method"] = "table_test(max_seconds) finished exactly on a second run"
        extra["bounds"] = [float(res.pvalue), float(res.pvalue)]
    else:
        extra["bound_method"] = (f"exactcounts.table_test(stat='{stat}', max_seconds={LIMIT:.0f}): certified bounds "
                                 "(a Chernoff bound with Young's inequality, the exact search, then the Fourier method)")
        extra["bound_detail"] = f"{res.method} ({res.note})"
        extra["bounds"] = [float(res.p_lower), float(res.p_upper)]
    out["bound_p"] = extra["bounds"][1]


def do_gof(r, x, p, stat):
    pvalue = lambda *a, **k: ec.multinomial_test(*a, max_seconds=math.inf, **k).pvalue
    x = ints(x); p = list(np.array(p, float) / sum(p)); n = sum(x)
    e = np.array(p) * n
    if stat == "llr":
        s = stats.power_divergence(x, e, lambda_="log-likelihood"); sname = "G (likelihood ratio)"
        am = "scipy.stats.power_divergence(lambda_='log-likelihood'), chi-square df=k-1"
    else:
        s = stats.chisquare(x, e); sname = "Pearson X2"
        am = "scipy.stats.chisquare, chi-square df=k-1"
    pe, t, how, est = ours_py(lambda: pvalue(x, p, stat=stat))
    out = dict(k=len(x), n=n, statistic_name=sname, statistic_recomputed=float(s.statistic), approx_p=float(s.pvalue),
               approx_method=am, exact_p=fl(pe), exact_stat_used=stat, exact_status=est,
               exact_method=f"exactcounts.multinomial_pvalue(stat='{stat}', method='auto', theta=0): exact sum over the multinomial null (last-level bypass / meet in the middle)", time_ours_s=t)
    extra = {"time_ours_protocol": how}
    if t is not None and t < 5:
        for s2 in ("chisq", "llr", "prob"):
            if s2 != stat: extra[f"exact_p_{s2}"] = lim_val(lambda: pvalue(x, p, stat=s2))
    if est != "ok":
        try:
            b = limited(lambda: ec.multinomial_test(x, p, stat=stat, theta=1.0, max_seconds=math.inf))[0]
            out["bound_p"] = float(b.pvalue)
            extra["chernoff_p"] = out["bound_p"]  # the Chernoff bound alone
            extra["bound_method"] = "exactcounts.multinomial_pvalue(theta=1.0, full=True): certified upper bound (Chernoff), below_theta=" + str(b.below_theta)
        except CallTimeout:
            extra["bound_method"] = "bound also stopped at 60 s"
        except RuntimeError as e:
            extra["bound_method"] = f"bound failed: {e}"
        try:   # certified bounds from the chain over the cells (binned statistic)
            res = limited(lambda: ec.multinomial_test(x, p, stat, method="dp", max_seconds=LIMIT), lim=LIMIT + 15)[0]
            extra["bounds"] = [float(res.p_lower), float(res.p_upper)]
            extra["bound_method"] = (extra.get("bound_method", "") + f"; exactcounts.multinomial_test(stat='{stat}', method='dp', "
                                     f"max_seconds={LIMIT:.0f}): certified bounds (chain over the cells, binned statistic)")
            out["bound_p"] = min(out.get("bound_p") or 1.0, extra["bounds"][1])
        except CallTimeout:
            extra["bound_method"] = extra.get("bound_method", "") + "; chain also stopped"
        except RuntimeError as e:
            extra["bound_method"] = extra.get("bound_method", "") + f"; chain failed: {e}"
    if stat == "prob":
        out["statistic_name"] = "Pearson X2 (exact p uses probability ordering)"
    if ARGS.existing:
        ex = r_exactmultinom(x, p, stat)
        out.update(existing_exact_tool="R ExactMultinom::multinom.test 0.1.3", existing_exact_p=ex["p"], time_existing_exact_s=ex["t"],
                   existing_exact_setting=ex["setting"])
        st = ex["status"]
        if st == "ok":
            q = ex["p"]
            if q < 0: st = "negative output"
            elif pe is None: st = "ok (no reference: our tool stopped)"
            elif pe > 0 and abs(q / pe - 1) > 1e-3: st = f"inaccurate (relative error {abs(q / pe - 1):.2g})"
            elif pe == 0 and q != 0: st = "inaccurate (true p underflows double precision)"
        out["existing_exact_status"] = st
    return out, extra


def do_hwe(r, counts, stat):
    """Hardy-Weinberg equilibrium at one biallelic locus, counts [n_AA, n_AB, n_BB]. One parameter (the allele
    frequency) is estimated: the approximation is Pearson X^2 on 1 df, and the exact test is conditional on the
    allele counts (Haldane 1954), by the recurrence of Wigginton, Cutler and Abecasis (2005) (tools/hwe.py,
    checked against full enumeration by tools/check_hwe.py). Ordering: X^2 (chisq) or the probability (prob,
    the P_HWE of Wigginton et al.); the other ordering is in extra."""
    import hwe
    x = ints(counts)
    if len(x) != 3:
        raise ValueError("hwe: counts must be [n_AA, n_AB, n_BB]")
    stat = "prob" if stat == "prob" else "chisq"
    h, t, how, est = ours_py(lambda: hwe.hwe_test(x))
    h = h or hwe.hwe_test(x)
    pe = h["p_exact_prob"] if stat == "prob" else h["p_exact_chisq"]
    other = "chisq" if stat == "prob" else "prob"
    out = dict(k=3, n=sum(x), statistic_name="Pearson X2 (HWE, expected counts from the allele frequency of the sample)",
               statistic_recomputed=h["x2"], approx_p=h["p_chisq_1df"],
               approx_method="Pearson X2 with the expected counts N p^2, 2 N p q, N q^2 (p: allele frequency of the sample), chi-square df = 1",
               exact_p=fl(pe), exact_stat_used=stat, exact_status=est,
               exact_method=("tools/hwe.py: exact test of HWE given the allele counts (Haldane 1954), law of the number of "
                             "heterozygotes by the recurrence of Wigginton et al. (2005); ordering by "
                             + ("the probability (P_HWE)" if stat == "prob" else "X2")),
               time_ours_s=t, existing_exact_tool="none run (the exact test is a sum of at most N/2 + 1 terms)",
               existing_exact_status="not run (trivial)")
    extra = {"time_ours_protocol": how, f"exact_p_{other}": h[f"p_exact_{other}"], "n_minor_allele": h["n_minor"],
             "variant_p_yates": h["p_yates_1df"], "variant_stat_yates": h["yates"],
             "variant_p_g": h["p_g_1df"], "variant_stat_g": h["g"],
             # not variants (no reading of the HWE test gives them); kept to explain the printed values
             "hwe_p_chisq_2df": h["p_chisq_2df"], "hwe_p_midp": h["p_midp_prob"],
             "hwe_p_low": h["p_low"], "hwe_p_high": h["p_high"]}
    return out, extra


def drop_empty(x, y):
    keep = [i for i in range(len(x)) if x[i] + y[i] > 0]
    return [x[i] for i in keep], [y[i] for i in keep]



def ffh_statistic(T):
    """The statistic that SPSS (and StatXact) prints for the Fisher-Freeman-Halton test of an r x c table:
    -2 log(gamma P), with P the hypergeometric probability of the table given its totals and
    gamma = (2 pi)^((r-1)(c-1)/2) N^(-(rc-1)/2) prod_i n_i^((c-1)/2) prod_j c_j^((r-1)/2) (empty rows and columns
    removed). Papers often label it chi-square. None for 2 x 2 tables (SPSS prints no statistic there)."""
    from scipy.special import gammaln
    T = np.asarray(T, float)
    T = T[:, T.sum(0) > 0]
    T = T[T.sum(1) > 0]
    r, c = T.shape
    if (r - 1) * (c - 1) < 2:
        return None
    N, ni, cj = T.sum(), T.sum(1), T.sum(0)
    logp = gammaln(ni + 1).sum() + gammaln(cj + 1).sum() - gammaln(N + 1) - gammaln(T + 1).sum()
    logg = ((r - 1) * (c - 1) / 2 * math.log(2 * math.pi) - (r * c - 1) / 2 * math.log(N)
            + (c - 1) / 2 * np.log(ni).sum() + (r - 1) / 2 * np.log(cj).sum())
    return float(-2 * (logg + logp))


def linear_by_linear(T):
    """The linear-by-linear association statistic that SPSS prints for every table, M^2 = (N - 1) r^2, with r the
    correlation of the row and column numbers 1, 2, ... (chi-square on 1 df). For a 2 x 2 table it is the N - 1
    chi-square test. Papers sometimes print it as the chi-square test of the table."""
    T = np.asarray(T, float)
    T = T[:, T.sum(0) > 0]
    T = T[T.sum(1) > 0]
    if min(T.shape) < 2:
        return None
    N = T.sum()
    u, v = np.arange(T.shape[0], dtype=float), np.arange(T.shape[1], dtype=float)
    pu, pv = T.sum(1) / N, T.sum(0) / N
    mu, mv = (u * pu).sum(), (v * pv).sum()
    su, sv = math.sqrt(((u - mu) ** 2 * pu).sum()), math.sqrt(((v - mv) ** 2 * pv).sum())
    if su == 0 or sv == 0:
        return None
    r = (np.outer(u - mu, v - mv) * T).sum() / N / (su * sv)
    m2 = float((N - 1) * r * r)
    return m2, float(stats.chi2.sf(m2, 1))


def table_variants(T):
    """Common variants of a test on a table, for the consistency checks only: a reported value that matches
    one of them is not a reporting error, but a variant that the paper may not name (extra.p_variant)."""
    T = np.asarray(T)
    v = {}
    f = ffh_statistic(T)
    if f is not None:
        v["variant_stat_ffh"] = f
    lbl = linear_by_linear(T)
    if lbl is not None:
        v["variant_stat_lbl"], v["variant_p_lbl"] = lbl
    try:
        g = stats.chi2_contingency(T, correction=False, lambda_="log-likelihood")
        v["variant_p_g"], v["variant_stat_g"] = float(g[1]), float(g[0])
        if T.shape == (2, 2):
            y = stats.chi2_contingency(T, correction=True)
            v["variant_p_yates"], v["variant_stat_yates"] = float(y[1]), float(y[0])
            v["variant_p_fisher_one_sided"] = float(min(stats.fisher_exact(T, alternative=a).pvalue for a in ("less", "greater")))
            v["variant_p_chisq_one_sided"] = float(stats.chi2_contingency(T, correction=False)[1]) / 2
    except ValueError:
        pass
    return v

def do_contingency(r, x, y, stat, alternative):
    if stat not in ("prob", "chisq"):   # G-tests on tables: probability ordering (see README)
        stat = "prob"
    x, y = drop_empty(ints(x), ints(y))
    T = np.array([x, y]); n = int(T.sum())
    c = stats.chi2_contingency(T, correction=False)
    out = dict(k=len(x), n=n, statistic_name="Pearson X2", statistic_recomputed=float(c[0]), approx_p=float(c[1]),
               approx_method="scipy.stats.chi2_contingency(correction=False), chi-square df=k-1")
    if "g-test" in (r.get("test_reported") or "").lower():
        g = stats.chi2_contingency(T, correction=False, lambda_="log-likelihood")
        out.update(statistic_name="G (likelihood ratio)", statistic_recomputed=float(g[0]), approx_p=float(g[1]),
                   approx_method="scipy.stats.chi2_contingency(lambda_='log-likelihood'), chi-square df=k-1")
    extra = {"min_expected": float(c[3].min())}
    extra.update(table_variants(T))
    if alternative == "one-sided":
        if len(x) != 2: raise ValueError("one-sided only for 2x2")
        a1 = stats.fisher_exact(T, alternative="less").pvalue; a2 = stats.fisher_exact(T, alternative="greater").pvalue
        alt = "less" if a1 < a2 else "greater"
        pe, t, how, est = ours_py(lambda: stats.fisher_exact(T, alternative=alt).pvalue)
        z = np.sign((x[0] * y[1] - x[1] * y[0])) * math.sqrt(c[0])
        out.update(approx_p=float(stats.norm.sf(abs(z))), approx_method="one-sided Pearson (signed sqrt of X2, normal tail)",
                   exact_p=fl(pe), exact_status=est, exact_stat_used="prob (one-sided hypergeometric tail)",
                   exact_method=f"scipy.stats.fisher_exact(alternative='{alt}') (2x2 one-sided)", time_ours_s=t)
        extra["exact_p_two_sided_prob"] = lim_val(lambda: table_p([x, y], "prob"))
    else:
        pe, t, how, est = ours_py(lambda: table_p([x, y], stat))
        out.update(exact_p=fl(pe), exact_status=est, exact_stat_used=stat,
                   exact_method=f"exactcounts.table_test(stat='{stat}'): exact conditional test (multivariate hypergeometric); closed form for 2 x 2 and 2 x 3, else chain and two groups (network with meet in the middle)",
                   time_ours_s=t)
        other = "chisq" if stat == "prob" else "prob"
        extra[f"exact_p_{other}"] = lim_val(lambda: table_p([x, y], other))
        if est != "ok":
            table_bounds([x, y], stat, out, extra)
    extra["time_ours_protocol"] = how
    if ARGS.existing:
        ex = r_fisher(x, y)
        st = ex["status"]
        ref = out["exact_p"] if (stat == "prob" and alternative != "one-sided") else extra.get("exact_p_prob", extra.get("exact_p_two_sided_prob"))
        if st == "ok" and ref is not None and ref > 0 and ex["p"] is not None and abs(ex["p"] / ref - 1) > 1e-3:
            st = f"inaccurate (relative error {abs(ex['p'] / ref - 1):.2g} vs exact probability-ordered p)"
        out.update(existing_exact_tool="R fisher.test (FEXACT network algorithm, probability ordering, two-sided)",
                   existing_exact_p=ex["p"], existing_exact_status=st, time_existing_exact_s=ex["t"], existing_exact_setting=ex["setting"])
    return out, extra


def do_mwu(r, x, y):
    x = ints(x); y = ints(y)
    a = np.repeat(np.arange(len(x)), x); b = np.repeat(np.arange(len(y)), y)
    s = stats.mannwhitneyu(a, b, method="asymptotic", alternative="two-sided")
    pe, t, how, est = ours_py(lambda: ec.mann_whitney_test(x, y, "two-sided", max_seconds=math.inf).pvalue)
    out = dict(k=len(x), n=int(sum(x) + sum(y)), statistic_name="Mann-Whitney U1", statistic_recomputed=float(s.statistic),
               approx_p=float(s.pvalue), approx_method="scipy.stats.mannwhitneyu(method='asymptotic'), tie-corrected normal with continuity correction",
               exact_p=fl(pe), exact_status=est, exact_stat_used="U (two-sided, 2 x smaller tail, as scipy)",
               exact_method="exactcounts.mann_whitney_test: exact permutation law of U given the ties (two groups of levels for at most 6 levels, dynamic programming for more)", time_ours_s=t)
    extra = {"time_ours_protocol": how, "U2": float(sum(x) * sum(y) - s.statistic)}
    if ARGS.existing:
        tool, ex = r_rank_test(x, y)
        out.update(existing_exact_tool=tool, existing_exact_p=ex["p"], existing_exact_status=ex["status"],
                   time_existing_exact_s=ex["t"], existing_exact_setting=ex["setting"])
    return out, extra


def ks_dkw_bound(d, n):
    """Certified P(D >= d) <= 2 exp(-2 n d^2) (Massart's DKW inequality, valid for any F).
    Below about 1e-308 it underflows to 0 (log10 in extra.bound_log10)."""
    return min(1.0, 2 * math.exp(-2 * n * d * d))


def do_ks(r, counts, null, stat):
    import dp
    tp = json.loads(r["test_params"]) if r.get("test_params") else {}
    if stat == "ks2":
        x, y = (counts if isinstance(counts, list) else list(counts.values()))
        x = ints(x); y = ints(y); n1, n2 = sum(x), sum(y)
        a = np.repeat(np.arange(len(x)), x); b = np.repeat(np.arange(len(y)), y)
        s = stats.ks_2samp(a, b, method="asymp")
        d = float(ec.ks_test(x, y=y, max_seconds=math.inf).statistic)
        pe, t, how, est = ours_py(lambda: ec.ks_test(x, y=y, max_seconds=math.inf).pvalue)
        out = dict(k=len(x), n=n1 + n2, statistic_name="two-sample KS D", statistic_recomputed=d,
                   approx_p=float(s.pvalue), approx_method="scipy.stats.ks_2samp(method='asymp') (continuous theory)",
                   exact_p=fl(pe), exact_status=est, exact_stat_used="D (two-sided)",
                   exact_method="exactcounts.ks_test(y=...): chain over the cumulative counts, exact conditional (permutation) law given the pooled counts", time_ours_s=t)
        extra = {"time_ours_protocol": how, "alt_p_kolmogorov_limit": float(stats.kstwobign.sf(math.sqrt(n1 * n2 / (n1 + n2)) * d))}
        if est != "ok":
            out["bound_p"] = ks_dkw_bound(d, n1 * n2 / (n1 + n2))
        try:
            extra["scipy_ks_2samp_exact"] = limited(lambda: float(stats.ks_2samp(a, b, method="exact").pvalue))[0]
        except CallTimeout:
            extra["scipy_ks_2samp_exact"] = None
        if ARGS.existing:
            ex = r_ks2(x, y)
            st = ex["status"]
            if st == "ok" and pe and abs(ex["p"] / pe - 1) > 1e-3: st = f"inaccurate (relative error {abs(ex['p'] / pe - 1):.2g})"
            out.update(existing_exact_tool="R stats::ks.test(exact=TRUE) (exact with ties)", existing_exact_p=ex["p"], existing_exact_status=st,
                       time_existing_exact_s=ex["t"], existing_exact_setting=ex["setting"])
        return out, extra
    if stat in ("cvm1", "ad1"):
        return do_quad1(r, counts, null, stat)
    if stat == "cvm2":
        return do_cvm2(r, counts)
    if stat == "watson_u2":
        return do_watson1(r, counts, null)
    if stat == "brown_ud2":
        return do_brown1(r, counts, null)
    if stat not in ("ks1",):
        raise ValueError(f"exact_stat {stat} is not supported for ks_discrete")
    p = np.array(null, float) / sum(null)
    if counts:
        x = ints(counts); n = sum(x); d0 = float(dp.ks_stat(np.array(x), p))
    else:   # only D and n published: the exact p needs only D, n and p
        x = None; n = int(tp["n"]); d0 = float(tp["D"])
    approx = tp.get("approx", "kolmogorov_asymptotic")
    if approx == "ks2_on_proportions":   # the paper compared the 9 proportions with the 9 Benford proportions
        ap = float(stats.ks_2samp(np.array(x) / n, p).pvalue)
        am = "scipy.stats.ks_2samp on the k proportions vs the k null proportions (the paper's method; n treated as k)"
    else:
        ap = float(stats.kstwobign.sf(math.sqrt(n) * d0))
        am = "Kolmogorov limit, P(K > sqrt(n) D) (continuous theory; critical value 1.36/sqrt(n) at 0.05)"
    if x is not None:
        pe, t, how, est = ours_py(lambda: ec.ks_test(x, list(p), max_seconds=math.inf).pvalue)
        kmeth = "exactcounts.ks_test: chain over the cumulative counts (exact, discrete null)"
    else:
        pe, t, how, est = ours_py(lambda: dp.ks1_pvalue(d0, p, n))
        kmeth = "dp.ks1_pvalue (tools/dp.py; only D and n published): chain over the cumulative counts"
    out = dict(k=len(p), n=n, statistic_name="one-sample KS D (discrete null)", statistic_recomputed=d0,
               approx_p=ap, approx_method=am, exact_p=fl(pe), exact_status=est, exact_stat_used="D",
               exact_method=kmeth, time_ours_s=t)
    extra = {"time_ours_protocol": how, "alt_p_kstwo_finite_n": float(stats.kstwo.sf(d0, n))}
    if est != "ok":
        out["bound_p"] = ks_dkw_bound(d0, n)
        extra["bound_method"] = "DKW-Massart: P(D >= d) <= 2 exp(-2 n d^2)"
        extra["bound_log10"] = min(0.0, (math.log(2) - 2 * n * d0 * d0) / math.log(10))
    tool = "R KSgeneral::disc_ks_test(exact=TRUE)"
    if ARGS.existing and x is not None and n <= 100000:
        ex = r_ksgeneral(x, p)
        st = ex["status"]
        if st == "ok" and pe and abs(ex["p"] / pe - 1) > 1e-3: st = f"inaccurate (relative error {abs(ex['p'] / pe - 1):.2g})"
        out.update(existing_exact_tool=tool, existing_exact_p=ex["p"], existing_exact_status=st,
                   time_existing_exact_s=ex["t"], existing_exact_setting=ex["setting"])
    elif x is None:
        out.update(existing_exact_tool=tool, existing_exact_status="not run (needs the counts)")
    elif n > 100000:
        out.update(existing_exact_tool=tool, existing_exact_status="not run (n > 100000: data vector too large)")
    # else: --no-existing, the stored results of the existing tool are kept
    return out, extra


def r_dgof_cvm(x, p, typ="W2"):
    setup = f"""suppressMessages(library(dgof, lib.loc = "{DGOF_LIB}"))
x <- c({','.join(map(str, x))}); p <- c({','.join(repr(float(a)) for a in p)}); p <- p / sum(p)
z <- rep(seq_along(x), x); Fn <- stepfun(seq_along(p), c(0, cumsum(p)))"""
    o = r_call(setup, f"dgof::cvm.test(z, Fn, type = '{typ}')$p.value")
    if o["status"] == "timeout":
        return None, LIMIT, TIMEOUT_STATUS
    if o["status"] != "ok":
        return None, None, "failed: " + o.get("msg", "")
    return o["v"][0], o["t"], "ok"


def do_quad1(r, counts, null, stat):
    """One-sample discrete Cramer-von Mises W^2 (cvm1) or Anderson-Darling A^2 (ad1) of Choulakian, Lockhart
    and Stephens (1994): certified DP bounds (dp.cvm1_bounds with the cell weights, G = 2000); exact_p = midpoint,
    bounds in extra. Weights t_j = (p_j + p_{j+1}) / 2 (CLS), or p_j with test_params {"weights": "p"}.
    Approximation: dgof::cvm.test (asymptotic law of CLS)."""
    import dp
    tp = json.loads(r["test_params"]) if r.get("test_params") else {}
    wk = tp.get("weights", "t")
    x = ints(counts); n = sum(x); p = np.array(null, float) / sum(null)
    kind = "cvm" if stat == "cvm1" else "ad"
    w = float(ec.cvm_test(x, list(p), stat=kind, weights=wk, max_seconds=math.inf).statistic)
    def f():
        q = ec.cvm_test(x, list(p), stat=kind, weights=wk, grid=2000, max_seconds=math.inf)
        return (q.p_lower, q.p_upper)
    b, t, how, est = ours_py(f)
    pe = None if b is None else 0.5 * (b[0] + b[1])
    typ = "W2" if stat == "cvm1" else "A2"
    ap, ta, ast = (None, None, "not run") if not ARGS.existing or n > 100000 else r_dgof_cvm(x, p, typ)
    name = "W2" if stat == "cvm1" else "A2"
    out = dict(k=len(p), n=n, statistic_name=f"one-sample discrete {'CvM' if stat == 'cvm1' else 'Anderson-Darling'} {name} (weights {wk})",
               statistic_recomputed=w, approx_p=ap, approx_method=f"R dgof::cvm.test(type='{typ}') (asymptotic law of Choulakian et al. 1994)",
               exact_p=fl(pe), exact_status=est, exact_stat_used=name,
               exact_method="exactcounts.cvm_test (grid 2000): certified bounds, exact_p = midpoint", time_ours_s=t,
               existing_exact_tool="none (Monte Carlo or the asymptotic law only)", existing_exact_status="no exact tool")
    extra = {"time_ours_protocol": how, "bounds": None if b is None else [float(b[0]), float(b[1])],
             "time_dgof_s": ta, "dgof_status": ast}
    if b is not None and b[1] > 1.1 * b[0]:   # bounds not tight (tiny p): keep the certified upper bound only
        out.update(exact_p=None, bound_p=float(b[1]), exact_status="bound only")
    return out, extra


def do_watson1(r, counts, null):
    """One-sample discrete Watson U^2 (Choulakian et al. 1994): certified bounds by dp.watson1_bounds
    (chain over (S, A, B); A exact on a lattice for a uniform null). exact_p = midpoint when the bounds are
    within 10 %, else exact_status = 'bound only' with the bounds in extra."""
    import dp
    x = ints(counts); n = sum(x); p = np.array(null, float) / sum(null)
    u = float(ec.watson_test(x, list(p), cells=1e4, max_seconds=math.inf).statistic)
    def f(cells=1e8):
        q = ec.watson_test(x, list(p), cells=cells, max_seconds=math.inf)
        return (q.p_lower, q.p_upper)
    b, t, how, est = ours_py(f)
    alpha = fnum(r.get("alpha")) or 0.05
    refined = None
    if b is not None and b[0] < alpha <= b[1] and b[1] > b[0]:
        # the bounds contain alpha: one more call with a finer grid (2e8 cells, 3 GB), under the same limit
        b2, t2, how2, est2 = ours_py(lambda: f(2e8))
        if b2 is not None:
            refined = {"bounds_cells_1e8": [float(b[0]), float(b[1])], "time_cells_1e8_s": t}
            b, t, how, est = b2, t2, how2, est2
    ap, ta, ast = (None, None, "not run") if not ARGS.existing or n > 100000 else r_dgof_cvm(x, p, "U2")
    out = dict(k=len(p), n=n, statistic_name="one-sample discrete Watson U2", statistic_recomputed=u,
               approx_p=ap, approx_method="R dgof::cvm.test(type='U2') (asymptotic law of Choulakian et al. 1994)",
               exact_p=None if b is None else 0.5 * (b[0] + b[1]), exact_status=est, exact_stat_used="U2",
               exact_method="exactcounts.watson_test: certified bounds (chain over (S, A, B)), exact_p = midpoint", time_ours_s=t,
               existing_exact_tool="none (Monte Carlo or the asymptotic law only)", existing_exact_status="no exact tool")
    extra = {"time_ours_protocol": how, "bounds": None if b is None else [float(b[0]), float(b[1])],
             "time_dgof_s": ta, "dgof_status": ast}
    if refined:
        extra.update(refined)
        extra["grid_refined"] = "cells=2e8: the bounds with cells=1e8 contain alpha"
        out["exact_method"] += "; grid of 2e8 cells when the bounds of 1e8 cells contain alpha"
    if b is not None and b[1] > 1.1 * b[0]:
        out.update(exact_p=None, bound_p=float(b[1]), exact_status="bound only")
    return out, extra


def watson_limit_sf(u):
    """P(U^2 > u) for the limit law of the continuous Watson U^2: 2 sum_{m>=1} (-1)^(m-1) exp(-2 m^2 pi^2 u)."""
    if u <= 0:
        return 1.0
    s = 0.0
    for m in range(1, 200):
        t = math.exp(-2 * m * m * math.pi ** 2 * u)
        s += t if m % 2 else -t
        if t < 1e-300:
            break
    return min(1.0, max(0.0, 2 * s))


def brown_ud2(x, p):
    """Brown (1994) U_d^2, equations 4 and 5 of Humphreys and Ruxton (2017)."""
    x = np.asarray(x, float); p = np.asarray(p, float); n = x.sum()
    D = x - n * p
    Y = np.cumsum(D) - D / 2
    return float(((p * Y ** 2).sum() - (p * Y).sum() ** 2) / n + (p ** 2 * (1 - p / 2)).sum() / 6
                 + (p * D ** 2).sum() / (12 * n))


def do_brown1(r, counts, null):
    """One-sample Brown (1994) U_d^2 for grouped circular data: exactcounts.watson_test(variant='brown'), the lists
    (exact p) or, when they stop, a certified upper bound from Watson's U^2 (U_d^2 <= U^2 + C0, p_lower = 0).
    Approximation: the limit law of the continuous Watson U^2 (the grouping correction of Brown aims at it)."""
    x = ints(counts); n = sum(x); p = np.array(null, float) / sum(null)
    u = brown_ud2(x, p)
    def f():
        q = ec.watson_test(x, list(p), cells=1e8, variant="brown", max_seconds=math.inf)
        return (q.p_lower, q.p_upper, q.exact, q.statistic, q.method + " " + ("lists" if q.note in ("", "cuts") else q.note))
    b, t, how, est = ours_py(f)
    out = dict(k=len(p), n=n, statistic_name="one-sample discrete Brown U_d2 (grouped Watson U2)", statistic_recomputed=u,
               approx_p=watson_limit_sf(u), approx_method="limit law of the continuous Watson U^2 at U_d^2: 2 sum (-1)^(m-1) exp(-2 m^2 pi^2 u)",
               exact_p=None if b is None else float(b[1]), exact_status=est, exact_stat_used="U_d2",
               exact_method="exactcounts.watson_test(variant='brown'): lists of the pairs (A, B) of the chain (exact p); else a certified upper bound from the grid of Watson's U^2 (U_d^2 <= U^2 + C0)",
               time_ours_s=t, existing_exact_tool="none (Monte Carlo only)", existing_exact_status="no exact tool")
    extra = {"time_ours_protocol": how, "bounds": None if b is None else [float(b[0]), float(b[1])]}
    if b is not None:
        extra["statistic_package"] = float(b[3]); extra["method_package"] = b[4]
        if not b[2]:
            out.update(exact_p=None, bound_p=float(b[1]), exact_status="bound only")
    return out, extra


def do_cvm2(r, counts):
    """Two-sample CvM with ties (permutation law given the pooled counts): certified DP bounds (dp.cvm2_bounds)."""
    import dp
    x, y = (counts if isinstance(counts, list) else list(counts.values()))
    x, y = ints(x), ints(y)
    def f():
        q = ec.cvm_test(x, y=y, grid=2000, max_seconds=math.inf)
        return (q.statistic, q.p_lower, q.p_upper)
    res, t, how, est = ours_py(f)
    a = np.repeat(np.arange(len(x)), x); b_ = np.repeat(np.arange(len(y)), y)
    ap = float(stats.cramervonmises_2samp(a, b_, method="asymptotic").pvalue)
    w, lo, hi = (None, None, None) if res is None else res
    out = dict(k=len(x), n=sum(x) + sum(y), statistic_name="two-sample CvM W2 with ties (pooled-count weights)",
               statistic_recomputed=w, approx_p=ap, approx_method="scipy.stats.cramervonmises_2samp(method='asymptotic') (continuous theory)",
               exact_p=None if res is None else 0.5 * (lo + hi), exact_status=est, exact_stat_used="W2",
               exact_method="exactcounts.cvm_test(y=..., grid 2000): certified bounds of the permutation law, exact_p = midpoint", time_ours_s=t,
               existing_exact_tool="scipy.stats.cramervonmises_2samp(method='exact')", existing_exact_status="not valid with ties")
    extra = {"time_ours_protocol": how, "bounds": None if res is None else [float(lo), float(hi)]}
    if res is not None and hi > 1.1 * lo:
        out.update(exact_p=None, bound_p=float(hi), exact_status="bound only")
    return out, extra


def do_maxz(r, counts, null):
    """Max-|z| digit test (Nigrini z with continuity correction) or max |Pearson residual|:
    exact family-wise p = 1 - P(box) by the Levin convolution (maxz.py / dp.py)."""
    import maxz
    tp = json.loads(r["test_params"]) if r.get("test_params") else {}
    x = np.array(ints(counts)); p = np.array(null, float) / sum(null); n = int(x.sum()); k = len(p)
    kind = tp.get("z", "nigrini_cc")
    if kind == "pearson_residual":
        E = n * p; rr = np.abs(x - E) / np.sqrt(E); zmax = float(rr.max())
        def f():
            rm = zmax * (1 - 1e-9)
            lo = (np.floor(E - rm * np.sqrt(E)) + 1).astype(int); hi = (np.ceil(E + rm * np.sqrt(E)) - 1).astype(int)
            return 1 - maxz.box2(lo, hi, p, n)
        name = "max |Pearson residual|"
    else:
        # the C++ function; it is not in the public interface
        from exactcounts import _testing
        mz = lambda: _testing.maxz_counts(x.tolist(), list(p), True)
        zmax = float(mz()["statistic"])
        f = lambda: mz()["pvalue"]
        name = "max Nigrini z (continuity corrected)"
    ps = float(2 * stats.norm.sf(zmax))
    pe, t, how, est = ours_py(f)
    out = dict(k=k, n=n, statistic_name=name, statistic_recomputed=zmax, approx_p=min(1.0, k * ps),
               approx_method="Bonferroni: k x two-sided normal p of the largest z", exact_p=fl(pe), exact_status=est,
               exact_stat_used=name, exact_method="1 - P(box) by the chain (Levin's convolution): maxz_1sample of the C++ core, or tools/maxz.box2 for Pearson residuals", time_ours_s=t,
               existing_exact_tool="none", existing_exact_status="no exact tool")
    extra = {"time_ours_protocol": how, "alt_p_single_cell": ps, "alt_p_sidak": 1 - (1 - ps) ** k}
    return out, extra


def do_unconditional(r, counts):
    """Barnard / Boschloo unconditional exact test for 2 x 2 (counts [[events1, non1], [events2, non2]])."""
    tp = json.loads(r["test_params"]) if r.get("test_params") else {}
    test = tp.get("test", "boschloo"); alt = tp.get("alternative", "two-sided")
    g1, g2 = ints(counts[0]), ints(counts[1])
    T = np.array([[g1[0], g2[0]], [g1[1], g2[1]]])     # columns = samples (scipy convention)
    c = stats.chi2_contingency(T, correction=False)
    ap = float(c[1])
    if alt != "two-sided":
        z = (g1[0] / sum(g1) - g2[0] / sum(g2)); sgn = 1 if z > 0 else -1
        ap = float(stats.norm.sf(math.sqrt(c[0]))) if (sgn > 0) == (alt == "greater") else float(stats.norm.cdf(math.sqrt(c[0])))
    fisher = float(stats.fisher_exact(T, alternative=alt).pvalue)
    TL = T.tolist()
    fn = (lambda: ec.barnard_test(TL, alt, max_seconds=math.inf).pvalue) if test == "barnard" else (lambda: ec.boschloo_test(TL, alt, max_seconds=math.inf).pvalue)
    pe, t, how, est = ours_py(fn)
    out = dict(k=2, n=int(T.sum()), statistic_name="Pearson X2", statistic_recomputed=float(c[0]), approx_p=ap,
               approx_method="Pearson chi-square (normal tail for one-sided)", exact_p=fl(pe), exact_status=est,
               exact_stat_used=f"{test} ({alt})", exact_method=f"exactcounts.{test}_test (O(n) terms per nuisance value; grid and golden-section maximization)",
               time_ours_s=t)
    extra = {"time_ours_protocol": how, "exact_p_fisher": fisher}
    sf = stats.barnard_exact if test == "barnard" else stats.boschloo_exact
    try:
        v, t1 = limited(lambda: float(sf(T, alternative=alt).pvalue))
        if t1 < LONG_CALL:
            _, t1, h2 = time_py(lambda: float(sf(T, alternative=alt).pvalue))
        st = "ok" if (pe is None or abs(v / pe - 1) <= 1e-3 or abs(v - pe) < 1e-9) else \
            (f"inaccurate (misses the maximum over the nuisance parameter: {v:.4g} < {pe:.4g})" if v < pe else f"inaccurate (relative error {abs(v / pe - 1):.2g})")
        out.update(existing_exact_p=v, time_existing_exact_s=t1, existing_exact_status=st)
    except CallTimeout:
        out.update(existing_exact_p=None, time_existing_exact_s=LIMIT, existing_exact_status=TIMEOUT_STATUS)
    out.update(existing_exact_tool=f"scipy.stats.{test}_exact (n=32)", existing_exact_setting="default settings")
    return out, extra


def do_rxc(r, counts):
    """r x c tables with r >= 3: exactcounts.table_test and R fisher.test, each under the limit."""
    T = np.array([ints(rw) for rw in counts]); T = T[:, T.sum(0) > 0]; T = T[T.sum(1) > 0]
    c = stats.chi2_contingency(T, correction=False)
    out = dict(k=int(T.shape[1]), n=int(T.sum()), statistic_name="Pearson X2", statistic_recomputed=float(c[0]),
               approx_p=float(c[1]), approx_method="scipy.stats.chi2_contingency(correction=False)",
               exact_p=None, exact_status="out of scope", exact_method="out of scope", exact_stat_used="")
    extra = {"rows": int(T.shape[0]), "min_expected": float(c[3].min())}
    extra.update(table_variants(T))
    st = (r.get("exact_stat") or "prob").strip() or "prob"
    st = st if st in ("prob", "chisq") else "prob"
    other = "chisq" if st == "prob" else "prob"
    TL = T.tolist()
    pe, t, how, est = ours_py(lambda: table_p(TL, st))
    out.update(exact_p=fl(pe), exact_status=est, time_ours_s=t, exact_stat_used=st,
               exact_method=f"exactcounts.table_test(stat='{st}'): chain and two groups (network over the columns, meet in the middle; state = sorted remaining row totals)")
    if est != "ok":
        table_bounds(TL, st, out, extra)
    extra["time_ours_protocol"] = how
    if est == "ok" and t is not None and t < 5:
        extra[f"exact_p_{other}"] = lim_val(lambda: table_p(TL, other))
    if ARGS.existing:
        ex = r_fisher_rows(T)
        out.update(existing_exact_tool="R fisher.test (FEXACT network algorithm, probability ordering, two-sided)",
                   existing_exact_p=ex["p"], existing_exact_status=ex["status"], time_existing_exact_s=ex["t"], existing_exact_setting=ex["setting"])
    return out, extra


def alternatives(k, w):
    p = np.full(k, 1 / k)
    a = w * math.sqrt(k - 1) / k
    one = p.copy(); one[0] += a; one[1:] -= a / (k - 1)
    i = np.arange(k) - (k - 1) / 2
    b = w / math.sqrt(k * np.sum(i ** 2))
    lin = p + b * i
    return p, one, lin


def do_power(r, pp):
    power = ec.multinomial_power
    w, n, k, alpha = pp["w"], int(pp["n"]), int(pp["k"]), float(pp["alpha"])
    df = k - 1; crit = stats.chi2.isf(alpha, df)
    approx = float(stats.ncx2.sf(crit, df, n * w * w))
    p, one, lin = alternatives(k, w)
    if min(one) < 0 or min(lin) < 0: raise ValueError("alternative outside simplex")
    pe, t, how, est = ours_py(lambda: power(list(one), list(p), n, alpha=alpha, stat="chisq", t=crit))
    out = dict(k=k, n=n, statistic_name="power", statistic_recomputed=None, approx_p=approx,
               approx_method="noncentral chi-square, ncp = n w^2 (G*Power)", exact_p=fl(pe), exact_status=est,
               exact_stat_used="power of Pearson X2 test with asymptotic critical value, one-cell alternative",
               exact_method="exactcounts.multinomial_power (exact multinomial sum)", time_ours_s=t,
               existing_exact_tool="none (G*Power uses the noncentral chi-square)", existing_exact_status="no exact tool")
    extra = {"time_ours_protocol": how, "alt_one_cell": list(map(float, one)), "alt_linear": list(map(float, lin)),
             "exact_power_linear_alt": lim_val(lambda: power(list(lin), list(p), n, alpha=alpha, stat="chisq", t=crit)),
             "exact_power_exact_level_one_cell": lim_val(lambda: power(list(one), list(p), n, alpha=alpha, stat="chisq")),
             "note": "p-value columns hold power for this family"}
    return out, extra

# --------------------------------------------------------------- one row


def input_hash(r):
    d = {c: str(r.get(c, "")) for c in HASH_COLS}
    d.update({c: str(r[c]) for c in SIZE_COLS if r.get(c) not in (None, "")})
    s = json.dumps(d, sort_keys=True)
    return hashlib.sha256(s.encode()).hexdigest()[:16]


def is_size_row(r):
    return str(r.get("counts_public", "")).strip().lower() == "false"


def num_or_none(v):
    try:
        return int(float(str(v).replace(",", "").strip()))
    except (TypeError, ValueError):
        return None


def shape_cols(res):
    """counts_public, k, r, n for every row: from the counts, or from the paper for rows without counts."""
    if is_size_row(res):
        res["counts_public"] = "false"
        res["k"], res["r"], res["n"] = (num_or_none(res.get(c)) for c in ("k_paper", "r_paper", "n_paper"))
        return res
    res["counts_public"] = "true"
    if res.get("r") in (None, ""):
        try:
            c = json.loads(res["counts"]) if res.get("counts") else None
        except Exception:
            c = None
        if res["test_family"] == "power":
            res["r"] = 1
        elif isinstance(c, list) and c and isinstance(c[0], list):
            res["r"] = sum(1 for row in c if sum(row) > 0)
        elif c is not None or res["test_family"] == "ks_discrete":
            res["r"] = 1
    return res


def synth_counts(fam, stat, k, rr, n, seed):
    """A table of the published size drawn under the null: multinomial with a uniform null for one-sample
    families; rows of equal size and columns of equal expected size (random table) otherwise.
    Of SYNTH_DRAWS draws, the one with the median Pearson X2 is kept."""
    rng = np.random.default_rng(seed)
    one = fam in ("gof_multinomial", "maxz_box") or (fam == "ks_discrete" and stat != "ks2")
    if one:
        draws = [rng.multinomial(n, [1 / k] * k) for _ in range(SYNTH_DRAWS)]
        x2 = [float(((d - n / k) ** 2).sum() / (n / k)) for d in draws]
    else:
        rows = rr if fam == "contingency_rxc" else 2
        R = [n // rows + (i < n % rows) for i in range(rows)]
        C = [n // k + (j < n % k) for j in range(k)]
        draws = [stats.random_table(R, C, seed=rng).rvs() for _ in range(SYNTH_DRAWS)]
        x2 = [float(stats.chi2_contingency(d, correction=False)[0]) if (d.sum(0) > 0).all() else 0.0 for d in draws]
    # the draw with the median Pearson X2: a typical test of this size (p about 0.5), not an extreme one
    d = draws[int(np.argsort(x2)[len(x2) // 2])]
    return d.tolist(), ([1] * k if one else None)


SYNTH_DRAWS = 9
SIZE_FAMILIES = ("gof_multinomial", "contingency_2xk", "contingency_rxc", "rank_ties", "ks_discrete", "maxz_box")


def compute_size_row(r):
    """Row without public counts: time the tools on one synthetic table of the published size.
    Only the time and status columns are kept; p-values and decisions stay empty."""
    res = shape_cols(dict(r)); extra = {"synthetic": True}
    fam, k, rr, n = r["test_family"], res["k"], res["r"], res["n"]
    if fam == "contingency_rxc" and (rr or 0) < 3: fam = "contingency_2xk"
    stat = r.get("exact_stat") or ("chisq" if fam == "gof_multinomial" else "ks1" if fam == "ks_discrete" else "prob")
    if fam not in SIZE_FAMILIES or not n or not k or k < 2 or (fam == "contingency_rxc" and not rr):
        extra["compute_error"] = "size row: family not timed or k, r, n not known"
    else:
        seed = int(hashlib.sha256(r["id"].encode()).hexdigest()[:8], 16)
        counts, null = synth_counts(fam, stat, k, rr, n, seed)
        s = dict(r); s.update(counts_public="true", test_family=fam, exact_stat=stat, counts=json.dumps(counts),
                              null_probs=json.dumps(null) if null else "", alternative="two-sided", test_params="")
        o = compute_row(s)
        e = json.loads(o.get("extra") or "{}") or {}
        for c in ("exact_status", "time_ours_s", "exact_method", "exact_stat_used", "existing_exact_tool",
                  "existing_exact_status", "time_existing_exact_s", "existing_exact_setting", "speedup_existing_over_ours"):
            res[c] = o.get(c)
        extra.update(synthetic_family=fam, synthetic_counts=counts, synthetic_exact_p=o.get("exact_p"),
                     synthetic_note="median-X2 table of 9 drawn under the null with the published k, r, n; times only")
        if "compute_error" in e: extra["compute_error"] = e["compute_error"]
    res["extra"] = json.dumps(extra, sort_keys=True)
    res["input_hash"] = input_hash(r)
    res["computed_at"] = time.strftime("%Y-%m-%dT%H:%M:%S")
    return res


def compute_row(r):
    if is_size_row(r):
        return compute_size_row(r)
    fam = r["test_family"]; stat = r.get("exact_stat") or ""
    counts = json.loads(r["counts"]) if r.get("counts") else None
    null = json.loads(r["null_probs"]) if r.get("null_probs") else None
    try:
        if fam == "gof_multinomial":
            out, extra = do_gof(r, counts, null or [1] * len(counts), stat or "chisq")
        elif fam == "hwe":
            out, extra = do_hwe(r, counts, stat or "chisq")
        elif fam == "contingency_2xk":
            out, extra = do_contingency(r, counts[0], counts[1], stat or "prob", r.get("alternative") or "two-sided")
        elif fam == "rank_ties":
            out, extra = do_mwu(r, counts[0], counts[1])
        elif fam == "ks_discrete":
            out, extra = do_ks(r, counts, null, stat or ("ks2" if counts and isinstance(counts[0], list) else "ks1"))
        elif fam == "maxz_box":
            out, extra = do_maxz(r, counts, null)
        elif fam == "unconditional_2x2":
            out, extra = do_unconditional(r, counts)
        elif fam == "contingency_rxc":
            out, extra = do_rxc(r, counts)
        elif fam == "power":
            out, extra = do_power(r, json.loads(r["power_params"]))
        else:
            raise ValueError("unknown test_family " + fam)
    except Exception as e:  # keep the row, record the failure
        out, extra = {}, {"compute_error": f"{type(e).__name__}: {e}"}
    res = dict(r); res.update(out)
    # --no-existing: keep the stored results of the existing tools (input unchanged)
    for c, v in (r.get("_old_existing") or {}).items():
        if res.get(c) is None:
            res[c] = v
    # the same for the approximation of R's dgof (Cramer-von Mises, Watson), not run either
    old_extra = r.get("_old_extra") or {}
    if extra.get("dgof_status") == "not run" and old_extra.get("dgof_status") not in (None, "not run"):
        extra.update(old_extra)
    res.pop("_old_existing", None)
    res.pop("_old_extra", None)
    shape_cols(res)
    finish(res, extra)
    res["extra"] = json.dumps(extra, sort_keys=True)
    res["input_hash"] = input_hash(r)
    res["computed_at"] = time.strftime("%Y-%m-%dT%H:%M:%S")
    return res


def _counts_of(res):
    c = res.get("counts")
    if isinstance(c, str):
        try:
            c = json.loads(c) if c else None
        except ValueError:
            c = None
    return c


def add_check_variants(res, extra):
    """Variants for the checks that the stored rows of earlier runs do not have (cheap, from the counts):
    the Fisher-Freeman-Halton statistic of SPSS for tables, and Yates' correction for multinomial counts with k = 2."""
    fam = res["test_family"]
    c = _counts_of(res)
    if not c:
        return
    try:
        if fam in ("contingency_2xk", "contingency_rxc") and "variant_stat_ffh" not in extra:
            f = ffh_statistic([[int(v) for v in row] for row in c])
            if f is not None:
                extra["variant_stat_ffh"] = f
        if fam in ("contingency_2xk", "contingency_rxc") and "variant_stat_lbl" not in extra:
            lbl = linear_by_linear([[int(v) for v in row] for row in c])
            if lbl is not None:
                extra["variant_stat_lbl"], extra["variant_p_lbl"] = lbl
        if fam == "gof_multinomial" and len(c) == 2 and "variant_p_yates" not in extra:
            null = res.get("null_probs")
            null = json.loads(null) if isinstance(null, str) and null else null
            p = np.array(null or [1, 1], float); p = p / p.sum()
            x = np.array(c, float); e = p * x.sum()
            if (e > 0).all():
                y = float((np.maximum(np.abs(x - e) - 0.5, 0) ** 2 / e).sum())
                extra["variant_stat_yates"], extra["variant_p_yates"] = y, float(stats.chi2.sf(y, 1))
    except (ValueError, TypeError):
        pass


def p_factor(rp, cands):
    """How far the printed p is from the nearest recomputed value, as a factor >= 1 (inf when not known).
    A printed 0 (for example "0.000") means p < half a unit of the last digit."""
    op, v, txt = rp
    cands = [c for c in cands if isinstance(c, float) and not math.isnan(c)]
    if not cands:
        return math.inf
    if op == "=" and v == 0:
        d = decimals(txt)
        op, v = "<", 0.5 * 10 ** (-(d or 0))
    if op == "=":
        return min((max(c / v, v / c) if c > 0 else math.inf) for c in cands)
    if op == "<":
        return min(c for c in cands) / v if v > 0 else math.inf
    m = max(cands)
    return v / m if m > 0 else math.inf


ERROR_CLASSES = ("decision", "statistic only", "p within 15%", "p 15-50%", "p factor 1.5-10", "p factor > 10", "found by reading")


def error_class(res, extra, rp, sc, pc, err, dr, da, de, cands):
    """Class of a reporting error, the most serious first:
    decision: the printed decision is neither the decision of the approximate nor of the exact p-value (and the
    printed p agrees with no reading of the test);
    statistic only: the printed p agrees (or none is printed), the printed statistic does not;
    p within 15%, p 15-50%, p factor 1.5-10, p factor > 10: distance between the printed p and the nearest
    recomputed value (any reading of the test), as a factor; found by reading: flagged by the audit, no check fails."""
    if pc is not True and dr is not None and da is not None and de is not None and dr != da and dr != de:
        return "decision"
    if pc is not False:
        return "statistic only" if sc is False else "found by reading"
    vals = list(cands) + [v for k_, v in extra.items() if k_.startswith("variant_p_") and isinstance(v, float)]
    f = p_factor(rp, vals)
    extra["p_error_factor"] = None if math.isinf(f) else f
    if f <= 1.15:
        return "p within 15%"
    if f <= 1.5:
        return "p 15-50%"
    return "p factor 1.5-10" if f <= 10 else "p factor > 10"


def finish(res, extra):
    pa, pe = fnum(res.get("approx_p")), fnum(res.get("exact_p"))
    alpha = fnum(res.get("alpha")) or 0.05
    res["exact_over_approx"] = (pe / pa) if (pa and pe is not None and pa > 0) else None
    to, te = fnum(res.get("time_ours_s")), fnum(res.get("time_existing_exact_s"))
    res["speedup_existing_over_ours"] = te / to if (to and te and res.get("exact_status") == "ok"
                                                    and str(res.get("existing_exact_status", "")).startswith("ok")) else None
    if pe is not None and pe == 0.0:
        extra["exact_p_underflow"] = "exact p is below the smallest double (about 1e-308) and prints as 0"
    fam = res["test_family"]
    rp = parse_reported_p(res.get("reported_p", ""))
    if fam == "power":
        for c in ("decision_reported", "decision_at_reported_alpha_approx", "decision_exact", "decision_change",
                  "reported_vs_exact_change", "decision_change_cause"):
            res[c] = None
        if rp and pe is not None:
            res["p_check"] = "consistent" if abs(rp[1] - (pa or 0)) <= 0.01 else "inconsistent"
        res["reporting_error"] = False if res.get("p_check") == "consistent" else None
        res["statistic_check"] = None
        res["reporting_error_class"] = None
        return
    if pa is None:
        res["reporting_error_class"] = None
        return
    add_check_variants(res, extra)
    bp = fnum(res.get("bound_p"))
    da = pa < alpha
    if pe is not None:
        de = pe < alpha
    elif bp is not None and bp < alpha:
        de = True; extra["decision_exact_from"] = "bound_p < alpha (certified)"
    elif extra.get("bounds") and extra["bounds"][0] >= alpha:
        de = False; extra["decision_exact_from"] = "lower bound >= alpha (certified)"
    else:
        de = None
    res["decision_at_reported_alpha_approx"] = da; res["decision_exact"] = de
    res["decision_change"] = (da != de) if de is not None else None
    dr = None
    if rp:
        op, v, _ = rp
        if op == "<" and v <= alpha + 1e-12: dr = True
        elif op == ">" and v >= alpha - 1e-12: dr = False
        elif op == "=": dr = v < alpha
    rsig = res.get("reported_significant")
    rsig = "" if rsig is None else str(rsig).strip().lower()   # a bool when the row is reused from the JSON
    if rsig in ("true", "false"): dr = rsig == "true"
    res["decision_reported"] = dr
    # consistency of reported statistic and p with the counts
    sname = res.get("statistic_name") or ""
    extra.pop("stat_variant", None); extra.pop("p_variant", None)   # set again below
    want = "X2" if sname.startswith("Pearson X2") else "G" if sname.startswith("G ") else "U" if sname.startswith("Mann") \
        else "D" if "KS D" in sname else "Z" if sname.startswith("max") else "A2" if "Anderson" in sname \
        else "W2" if "CvM W2" in sname else None
    rs_ = res.get("reported_statistic") or ""
    have = stat_label(rs_)
    sc = None
    if have and have == want:
        sc = stat_consistent(rs_, fnum(res.get("statistic_recomputed")))
        if sc is False and want == "U" and "U2" in extra:
            sc = stat_consistent(rs_, extra["U2"])
        if sc is False and want == "X2":
            for name in ("yates", "g", "ffh", "lbl"):
                if stat_consistent(rs_, extra.get(f"variant_stat_{name}")):
                    sc = True; extra["stat_variant"] = name; break
    # The linear-by-linear statistic of SPSS is the N - 1 chi-square test for a 2 x 2 table (a usual variant), and a
    # trend test for a larger table: a correct value, but not the one of the chi-square test that the paper names.
    # The two keep different names, so that the trend cases can be counted apart.
    is22 = res.get("test_family") == "contingency_2xk" and str(res.get("k")) == "2"
    if extra.get("stat_variant") == "lbl":
        extra["stat_variant"] = "n_minus_1" if is22 else "trend"
    res["statistic_check"] = None if sc is None else ("consistent" if sc else "inconsistent")
    cands = [pa, pe] + [v for k_, v in extra.items() if k_.startswith(("exact_p_", "alt_p_")) and isinstance(v, float)]
    pc = p_consistent(rp, cands, res.get("method_reported")) if rp else None
    if pc is False:
        for name in ("yates", "g", "fisher_one_sided", "chisq_one_sided", "lbl"):
            if p_consistent(rp, [extra.get(f"variant_p_{name}")], res.get("method_reported")):
                pc = True; extra["p_variant"] = name if name != "lbl" else ("n_minus_1" if is22 else "trend"); break
    if pc is False and pe is None:
        pc = None   # the exact p is unknown: cannot tell
    res["p_check"] = None if pc is None else ("consistent" if pc else "inconsistent")
    manual = (res.get("reporting_error_manual") or "").strip().lower()
    rebuilt = str(res.get("counts_rebuilt") or "").strip().lower() == "true"
    if manual == "not_checkable":
        err = None   # second reading: the paper's value comes from a test that the row does not model, or cannot be checked
    elif manual and manual not in ("false", "no"):
        err = True
    elif rebuilt and (sc is False or pc is False):
        err = None   # mismatch may come from the reconstruction
        msg = "mismatch with rebuilt counts: cannot tell reporting error from reconstruction error"
        parts = [q for q in (res.get("reporting_error_note") or "").split("; ") if q and q != msg]
        res["reporting_error_note"] = "; ".join(parts + [msg])   # once, also when finish() runs again
    elif sc is False or pc is False:
        err = True
        if not res.get("reporting_error_note"):
            parts = []
            if sc is False: parts.append(f"reported {res['reported_statistic']} but counts give {res['statistic_recomputed']:.4g}")
            if pc is False: parts.append(f"reported p {res['reported_p']} but counts give approx {pa:.3g}, exact {pe:.3g}")
            if pc is False and fam == "hwe" and rp and p_consistent(rp, [extra.get("hwe_p_chisq_2df")], None):
                parts.append("the printed p agrees with chi-square on 2 df, which ignores the estimated allele frequency")
            res["reporting_error_note"] = "; ".join(parts)
    elif sc is None and pc is None:
        err = None
    else:
        err = False
    res["reporting_error"] = err
    res["reporting_error_class"] = error_class(res, extra, rp, sc, pc, err, dr, da, de, cands) if err else None
    if dr is None or de is None:
        res["reported_vs_exact_change"] = None; res["decision_change_cause"] = None
    else:
        ch = dr != de
        res["reported_vs_exact_change"] = ch
        if not ch: cause = "none"
        elif err: cause = "reporting_error"
        elif da != de and dr == da: cause = "approximation"
        else: cause = "other"
        res["decision_change_cause"] = cause

# --------------------------------------------------------------- inputs and merge


def conforming_csvs(folder):
    out = []
    for f in sorted(glob.glob(os.path.join(folder, "*.csv"))):
        with open(f, newline="") as fh:
            hdr = next(csv.reader(fh), [])
        if all(c in hdr for c in REQUIRED):
            out.append(f)
    return out


def audit_name(folder):
    b = os.path.basename(os.path.normpath(folder))
    return b[4:] if b.startswith("lit_") else b


def size_csvs(folder):
    """CSVs of tests without public counts (sizes.csv of an audit): k, r, n but no counts column."""
    out = []
    for f in sorted(glob.glob(os.path.join(folder, "*.csv"))):
        with open(f, newline="") as fh:
            hdr = next(csv.reader(fh), [])
        if all(c in hdr for c in ("id", "doi", "test_family", "k", "n")) and "counts" not in hdr:
            out.append(f)
    return out


def size_to_input(r):
    """One row of a sizes.csv -> one input row with counts_public = false."""
    o = {c: r.get(c, "") for c in INPUT_COLS}
    o.update(counts_public="false", in_paper="true", k_paper=r.get("k", ""), r_paper=r.get("r", ""),
             n_paper=r.get("n", ""), data_source=r.get("source", "") or r.get("data_source", ""), counts="")
    return o


def add_folder(folder, audit):
    files = conforming_csvs(folder); sfiles = size_csvs(folder)
    if not files and not sfiles:
        sys.exit(f"{folder}: no CSV with the required columns {REQUIRED} (see README.md, 'Adding an audit')")
    rows = []
    for f in files + sfiles:
        for r in csv.DictReader(open(f, newline="")):
            r = size_to_input(r) if f in sfiles else {c: r.get(c, "") for c in INPUT_COLS}
            r["audit"] = audit
            r["field"] = r["field"] or audit
            r["id"] = r["id"] if r["id"].startswith(audit + "-") else f"{audit}-{r['id']}"
            rows.append(r)
    os.makedirs(os.path.join(HERE, "inputs"), exist_ok=True)
    dst = os.path.join(HERE, "inputs", audit + ".csv")
    with open(dst, "w", newline="") as fh:
        w = csv.DictWriter(fh, INPUT_COLS); w.writeheader(); w.writerows(rows)
    print(f"added {len(rows)} rows from {len(files) + len(sfiles)} file(s) to {dst}")


def load_inputs():
    rows = []
    for f in sorted(glob.glob(os.path.join(HERE, "inputs", "*.csv"))):
        for r in csv.DictReader(open(f, newline="")):
            r = {c: r.get(c, "") for c in INPUT_COLS}
            r["audit"] = r["audit"] or os.path.splitext(os.path.basename(f))[0]
            rows.append(r)
    rows.sort(key=lambda r: (AUDIT_ORDER.index(r["audit"]) if r["audit"] in AUDIT_ORDER else 99, r["id"]))
    miss = [r["id"] for r in rows if r["counts_rebuilt"] == "" and not is_size_row(r) and (r["data_source"] or "").lower().startswith("rebuilt")]
    if miss:
        print(f"warning: {len(miss)} rows have data_source 'rebuilt...' but no counts_rebuilt (they are checked): {miss[:5]}",
              flush=True)
    return rows


def canon_counts(r):
    try:
        c = json.loads(r["counts"])
    except Exception:
        return r["counts"]
    if r["test_family"] == "contingency_2xk":
        cols = sorted(tuple(t) for t in zip(*c) if sum(t) > 0)
        a = tuple(cols); b = tuple(sorted(tuple(reversed(t)) for t in cols))
        return str(min(a, b))
    return json.dumps(c)


def dedupe(rows):
    """Remove a row when it is the same test as a row before it: the same paper, test, counts and parameters, and
    either another audit (the same test, read twice) or the same description in the same audit. Two rows of one
    audit with different descriptions are two tests (for example two variables or two doses with the same counts)."""
    seen = {}; keep = []; removed = []
    for r in rows:
        key = (r["doi"].lower().strip(), r["test_family"], r.get("exact_stat", ""), r.get("alternative", ""), canon_counts(r),
               r.get("null_probs", ""), r.get("power_params", ""), r.get("test_params", ""))
        if r["counts"] or r.get("power_params") or r.get("test_params"):
            desc = " ".join((r.get("test_reported") or "").lower().split())
            twin = next((i for a, d, i in seen.get(key, []) if a != r["audit"] or d == desc), None)
            if twin is not None:
                removed.append({"id": r["id"], "audit": r["audit"], "duplicate_of": twin}); continue
            seen.setdefault(key, []).append((r["audit"], desc, r["id"]))
        keep.append(r)
    ids = [r["id"] for r in keep]
    dup = {i for i in ids if ids.count(i) > 1}
    if dup: sys.exit(f"duplicate ids: {sorted(dup)}")
    return keep, removed


def typed(r):
    o = {}
    for c in OUT_COLS:
        v = r.get(c)
        if c in ("counts", "null_probs", "power_params", "test_params", "extra"):
            o[c] = json.loads(v) if v not in (None, "") else None
        elif c in ("k", "r", "n", "year", "n_tests_same_size"):
            o[c] = num_or_none(v)
        elif c in ("alpha", "bound_p", "statistic_recomputed", "approx_p", "exact_p", "exact_over_approx", "time_ours_s",
                   "existing_exact_p", "time_existing_exact_s", "speedup_existing_over_ours"):
            o[c] = fnum(v)
        elif c in ("in_paper", "counts_public", "counts_rebuilt", "reported_significant", "decision_reported", "decision_at_reported_alpha_approx", "decision_exact", "decision_change",
                   "reported_vs_exact_change", "reporting_error"):
            o[c] = None if v in (None, "") else (v if isinstance(v, bool) else str(v).lower() == "true")
        else:
            o[c] = None if v in (None, "") else v
    return o


def csv_val(v):
    if v is None: return ""
    if isinstance(v, bool): return "true" if v else "false"
    if isinstance(v, float): return repr(v)
    return v


NEW_NAMES = [("exactcounts.pvalue(", "exactcounts.multinomial_pvalue("), ("exactcounts.gof_test(", "exactcounts.multinomial_test("),
             ("exactcounts.rank_test", "exactcounts.mann_whitney_test"), ("exactcounts.power ", "exactcounts.multinomial_power "),
             ("exactcounts.maxz_test,", "maxz_1sample of the C++ core,"), ("method='chain'", "method='dp'"),
             ("(rows / two groups)", "(last-level bypass / meet in the middle)")]


def main():
    global ARGS
    ap = argparse.ArgumentParser()
    ap.add_argument("--add", action="append", default=[])
    ap.add_argument("--audit", action="append", default=[])
    ap.add_argument("--reuse", action="store_true")
    ap.add_argument("--jobs", type=int, default=1)
    ap.add_argument("--no-existing", dest="existing", action="store_false")
    ap.add_argument("--timeout", type=float, default=900)
    ap.add_argument("--row-timeout", type=float, default=900)
    ap.add_argument("--only", default="", help="comma-separated ids to recompute (others reused)")
    ARGS = ap.parse_args()
    for i, f in enumerate(ARGS.add):
        add_folder(f, ARGS.audit[i] if i < len(ARGS.audit) else audit_name(f))
    if ARGS.add: ARGS.reuse = True
    rows, removed = dedupe(load_inputs())
    old = {}
    jf = os.path.join(HERE, "published_tests.json")
    if (ARGS.reuse or ARGS.only) and os.path.exists(jf):
        for o in json.load(open(jf))["rows"]:
            old[o["id"]] = o
    only = set(filter(None, ARGS.only.split(",")))
    todo, done = [], {}
    for r in rows:
        o = old.get(r["id"])
        if o and o.get("input_hash") == input_hash(r) and (not only or r["id"] not in only):
            done[r["id"]] = {c: (json.dumps(o[c]) if c in ("counts", "null_probs", "power_params", "test_params", "extra") and o.get(c) is not None else o.get(c)) for c in OUT_COLS}
            for c in ["reporting_error_manual", "exact_stat"] + SIZE_COLS + QUOTE_COLS + MARK_COLS: done[r["id"]][c] = r[c]
            # the note of the checks comes from the inputs; finish() adds the automatic note again when a check fails
            done[r["id"]]["reporting_error_note"] = r["reporting_error_note"]
            # the checks against the reported values are cheap: redo them, so a change of the check rules applies to all rows
            d = done[r["id"]]
            ex = json.loads(d["extra"]) if d.get("extra") else {}
            # the names of our functions changed on 2026-12-16 (one interface in Python and R)
            for old_name, new_name in NEW_NAMES:
                if d.get("exact_method"): d["exact_method"] = d["exact_method"].replace(old_name, new_name)
                for key in ("bound_method",):
                    if isinstance(ex.get(key), str): ex[key] = ex[key].replace(old_name, new_name)
            if not is_size_row(d):
                finish(d, ex); d["extra"] = json.dumps(ex, sort_keys=True)
        else:
            if not ARGS.existing and o and o.get("input_hash") == input_hash(r):
                r = dict(r, _old_existing={c: o.get(c) for c in ("existing_exact_tool", "existing_exact_p",
                                                                    "existing_exact_status", "time_existing_exact_s",
                                                                    "existing_exact_setting", "approx_p")},
                         _old_extra={k: (o.get("extra") if isinstance(o.get("extra"), dict)
                                         else json.loads(o.get("extra") or "{}") or {}).get(k)
                                     for k in ("dgof_status", "time_dgof_s")})
            todo.append(r)
    print(f"{len(rows)} rows, {len(todo)} to compute, {len(removed)} duplicates removed", flush=True)
    for res in run_rows(todo):
        done[res["id"]] = res
        print("done", res["id"], res.get("exact_p"), (json.loads(res["extra"]) or {}).get("compute_error", ""), flush=True)
    out = [shape_cols(done[r["id"]]) for r in rows]
    with open(os.path.join(HERE, "published_tests.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, OUT_COLS, extrasaction="ignore"); w.writeheader()
        for r in out: w.writerow({c: csv_val(r.get(c)) for c in OUT_COLS})
    meta = {"columns": OUT_COLS, "n_rows": len(out), "duplicates_removed": removed,
            "generated": time.strftime("%Y-%m-%dT%H:%M:%S"), "licence": "CC BY 4.0"}
    with open(jf, "w") as fh:
        json.dump({"meta": meta, "rows": [typed(r) for r in out]}, fh, indent=1, ensure_ascii=False)
    print(f"wrote {len(out)} rows")


def _worker(r, a, conn):
    global ARGS
    ARGS = a
    try:
        conn.send(compute_row(r))
    finally:
        conn.close()


def run_rows(todo):
    """Run rows in separate processes (ARGS.jobs at once), each with a wall limit
    of ARGS.row_timeout seconds; a row over the limit keeps its inputs and gets
    compute_error = timeout."""
    import multiprocessing as mp
    ctx = mp.get_context("spawn")
    pending = list(todo); running = []
    while pending or running:
        while pending and len(running) < ARGS.jobs:
            r = pending.pop(0); a, b = ctx.Pipe(False)
            p = ctx.Process(target=_worker, args=(r, ARGS, b)); p.start(); b.close()
            running.append((r, p, a, time.time()))
        time.sleep(0.05)
        for item in list(running):
            r, p, a, t0 = item
            if a.poll():
                try:
                    res = a.recv()
                except EOFError:
                    res = None
                p.join(); running.remove(item)
                if res is None:
                    res = approx_only(r); fail(res, "worker died")
                yield res
            elif not p.is_alive():
                running.remove(item); res = dict(r); fail(res, f"worker exit code {p.exitcode}"); yield res
            elif time.time() - t0 > ARGS.row_timeout:
                p.kill(); p.join(); running.remove(item)
                res = approx_only(r); fail(res, f"timeout: exact computation not finished after {ARGS.row_timeout:.0f} s (all tools together)")
                res["exact_method"] = "not finished"; res["time_ours_s"] = None
                finish(res, {}); yield res


def approx_only(r):
    res = dict(r)
    try:
        c = json.loads(r["counts"])
        if r["test_family"] == "gof_multinomial":
            p = np.array(json.loads(r["null_probs"]), float); p /= p.sum(); x = np.array(c); e = p * x.sum()
            s = stats.power_divergence(x, e, lambda_="log-likelihood") if r["exact_stat"] == "llr" else stats.chisquare(x, e)
            res.update(k=len(x), n=int(x.sum()), statistic_name="G (likelihood ratio)" if r["exact_stat"] == "llr" else "Pearson X2",
                       statistic_recomputed=float(s.statistic), approx_p=float(s.pvalue))
        elif r["test_family"] == "contingency_2xk":
            x, y = drop_empty(c[0], c[1]); cc = stats.chi2_contingency(np.array([x, y]), correction=False)
            res.update(k=len(x), n=sum(x) + sum(y), statistic_name="Pearson X2", statistic_recomputed=float(cc[0]), approx_p=float(cc[1]))
    except Exception:
        pass
    return res


def fail(res, msg):
    res["extra"] = json.dumps({"compute_error": msg})
    res["input_hash"] = input_hash(res)
    res["computed_at"] = time.strftime("%Y-%m-%dT%H:%M:%S")


def _init(a):
    global ARGS
    ARGS = a


if __name__ == "__main__":
    main()
