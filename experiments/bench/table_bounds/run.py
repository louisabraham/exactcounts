#!/usr/bin/env python3
"""The certified bounds of the p-value of r x c tables (Young's bound and the Fourier method), on synthetic tables.

Usage: python3 experiments/bench/table_bounds/run.py [cover] [width] [decide] [--quick] [--workers 4]
(no part: the three parts). Writes results/cover.jsonl, results/width.jsonl, results/decide.jsonl and
results/meta.json (load averages, times, workers of each part); --quick writes to results_quick/. Read by
paper/scripts/table_bounds_eval.py. The jobs that are already in a .jsonl file are skipped, so the script can
stop and restart. About 25 minutes with 3 or 4 workers (each worker runs one process at a time).

The observed tables: the expected counts e_ij = R_i C_j / N plus t times a fixed random pattern Z with
zero row and column sums, rounded to integers with the same totals (each cell rounded down or up; the
rounding with the smallest sum of |x - a| is found by a small integer program). t is found by bisection
for a target p.

1. cover: shapes 2x4, 2x6, 3x3, 3x4, 4x4, random totals (not all equal), N such that 2e4 to 2e6 tables
   have the totals. The p-value of full enumeration (bounds.cpp, enum: independent code) against the
   bounds: Young's bound, the Fourier method with the options of the library, and the Fourier method
   with a smaller goal (width 1e-3 p_upper) and no lower limit of p (fourier_min = 0). Targets of p
   from 0.5 to 1e-8. The exact p of the library (table_test) is a check of the enumeration.
2. width: tables beyond the 10-s frontier of the exact search, p near 0.05: the width of the Fourier
   interval at budgets 0.01 s to 30 s (one run per budget; the lattice is chosen for the budget), with
   the times of the updates of the bounds (RXCB_TRACE).
3. decide: shapes 3x6, 4x5, 4x6, 5x5, 6x6, two N each (one where the exact search is fast, one beyond the
   10-s frontier), p near 0.05 (targets 0.01 to 0.2) and far below (1e-3, 1e-6, 1e-12): Young's bound
   alone (no time limit), then the bounds as the library computes them with a time limit of 1 s and of
   10 s (Young's bound in a tenth of the time, then the Fourier method).
"""
import json
import math
import os
import subprocess
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.special import gammaln
from scipy.stats import chi2

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
BIN = HERE / "build" / "bounds"
RES = HERE / ("results_quick" if "--quick" in sys.argv else "results")
QUICK = "--quick" in sys.argv
WORKERS = int(sys.argv[sys.argv.index("--workers") + 1]) if "--workers" in sys.argv else 4
PARTS = [a for a in sys.argv[1:] if a in ("cover", "width", "decide")] or ["cover", "width", "decide"]
LOCK = threading.Lock()


def build():
    BIN.parent.mkdir(exist_ok=True)
    subprocess.run(["c++", "-O2", "-std=c++17", "-DRXCB_TRACE", "-I", str(ROOT / "core"), str(HERE / "bounds.cpp"),
                    "-o", str(BIN), "-lpthread"], check=True)


def uptime():
    return subprocess.run(["uptime"], capture_output=True, text=True).stdout.strip()


def load(path):
    out = {}
    if path.exists():
        for line in path.read_text().splitlines():
            if line.strip():
                d = json.loads(line)
                out[d["key"]] = d
    return out


def save(path, d):
    with LOCK, path.open("a") as f:
        f.write(json.dumps(d) + "\n")


# ------------------------------------------------------------------ tables
def margins(r, c, N, rng):
    """Random totals (Dirichlet(4) proportions, each total >= 2, not all equal)."""
    def one(k):
        while True:
            w = rng.dirichlet(np.full(k, 4.0)) * N
            v = np.floor(w).astype(int)
            for i in np.argsort(-(w - v))[: N - v.sum()]:
                v[i] += 1
            if v.min() >= 2 and len(set(v)) > 1:
                return [int(x) for x in v]
    return one(r), one(c)


def pattern(R, C, rng):
    """Expected counts e and a pattern z with zero row and column sums: z = x_v - e, with x_v the table of the
    north-west corner rule for a random order of the rows and of the columns (a vertex of the set of the
    tables with these totals: a table of very small p). e + t z is >= 0 for t in [0, 1]."""
    R, C = np.array(R), np.array(C)
    e = np.outer(R, C) / R.sum()
    pr, pc = rng.permutation(len(R)), rng.permutation(len(C))
    x = np.zeros(e.shape)
    rr, cc = R.copy(), C.copy()
    i = j = 0
    while i < len(R) and j < len(C):
        a, b = pr[i], pc[j]
        v = min(rr[a], cc[b])
        x[a, b] = v
        rr[a] -= v
        cc[b] -= v
        if rr[a] == 0:
            i += 1
        else:
            j += 1
    return e, x - e


def tmax(e, z):
    """The largest t with e + t z >= 0."""
    neg = z < -1e-12
    return float(np.min(e[neg] / -z[neg]))


def round_table(a, R, C):
    """Integers x with the totals R, C, each x_ij = floor(a_ij) or floor(a_ij) + 1, with the smallest sum of |x - a|."""
    f = np.floor(a + 1e-12)
    fr = np.clip(a - f, 0, 1)
    r, c = a.shape
    dr = np.array(R) - f.sum(axis=1)
    dc = np.array(C) - f.sum(axis=0)
    A = np.zeros((r + c, r * c))
    for i in range(r):
        A[i, i * c:(i + 1) * c] = 1
    for j in range(c):
        A[r + j, j::c] = 1
    b = np.concatenate([dr, dc])
    res = milp(c=-fr.ravel(), constraints=LinearConstraint(A, b, b), integrality=np.ones(r * c), bounds=Bounds(0, 1))
    if res.x is None:
        raise RuntimeError("no rounding")
    x = (f + np.round(res.x).reshape(r, c)).astype(int)
    assert (x.sum(axis=1) == R).all() and (x.sum(axis=0) == C).all() and x.min() >= 0
    return x


def tables_on_path(R, C, e, z, logp, target, iters=40):
    """Bisection on t for log p(t) = log target (p decreases with t, up to the rounding). Returns the table
    with the p nearest to the target (in log), its p, or None when the end of the path is above it."""
    lo, hi = 0.0, tmax(e, z) * (1 - 1e-9)
    seen = {}

    def at(t):
        x = round_table(e + t * z, R, C)
        k = x.tobytes()
        if k not in seen:
            seen[k] = (x, logp(x))
        return seen[k][1]

    if at(hi) > math.log(target) + math.log(3):
        return None
    for _ in range(iters):
        mid = 0.5 * (lo + hi)
        if at(mid) > math.log(target):
            lo = mid
        else:
            hi = mid
    x, lp = min(seen.values(), key=lambda v: abs(v[1] - math.log(target)))
    return x, lp


def asym_logp(x, stat):
    """log of the asymptotic p-value: chi-square law with (r - 1)(c - 1) degrees of freedom of X^2 (chisq),
    or of 2 (sum log x! - sum log Gamma(e + 1)) (prob). Only to find t."""
    x = np.asarray(x, float)
    R, C = x.sum(axis=1), x.sum(axis=0)
    e = np.outer(R, C) / x.sum()
    df = (x.shape[0] - 1) * (x.shape[1] - 1)
    s = ((x - e) ** 2 / e).sum() if stat == "chisq" else 2 * (gammaln(x + 1).sum() - gammaln(e + 1).sum())
    return float(chi2.logsf(max(s, 0.0), df))


# ------------------------------------------------------------------ the C++ program
class Enumerator:
    """bounds enum: every table with the totals; then the p-value of each table sent on stdin."""

    def __init__(self, R, C, maxn):
        self.p = subprocess.Popen([str(BIN), "enum", str(len(R)), str(len(C))] + [str(v) for v in R + C] + [str(maxn)],
                                  stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True, bufsize=1)
        self.head = json.loads(self.p.stdout.readline())

    def query(self, x):
        self.p.stdin.write(" ".join(str(v) for v in np.ravel(x)) + "\n")
        self.p.stdin.flush()
        return json.loads(self.p.stdout.readline())

    def close(self):
        self.p.stdin.close()
        self.p.wait()


def run_job(id_, x, stat, budget, young_frac=0.1, plan_frac=0.0, rel_goal=0.02, fourier_min=1e-5, hmax=4096):
    """bounds run: one job in a new process."""
    x = np.asarray(x)
    line = f"{id_} {stat} {budget} {young_frac} {plan_frac} {rel_goal} {fourier_min} {hmax} {x.shape[0]} {x.shape[1]} " + \
        " ".join(str(int(v)) for v in x.ravel())
    t0 = time.time()
    p = subprocess.run([str(BIN), "run"], input=line + "\n", capture_output=True, text=True)
    if p.returncode != 0 or not p.stdout.strip():
        return {"id": id_, "error": f"exit {p.returncode}: {p.stderr[-500:]}", "wall": time.time() - t0}
    d = json.loads(p.stdout)
    d["wall"] = time.time() - t0
    d["loadavg"] = os.getloadavg()[0]
    return d


def exact_search(x, stat, seconds):
    """table_test of the package in a new process (exact search with a time limit)."""
    code = ("import json, sys, time, exactcounts as ec; a = json.loads(sys.argv[1]); t0 = time.time(); "
            "r = ec.table_test(a['x'], a['stat'], max_seconds=a['s']); "
            "print(json.dumps({'p': r.pvalue, 'exact': r.exact, 'p_lower': r.p_lower, 'p_upper': r.p_upper, "
            "'seconds': time.time() - t0}))")
    arg = json.dumps({"x": np.asarray(x).tolist(), "stat": stat, "s": seconds})
    p = subprocess.run([sys.executable, "-c", code, arg], capture_output=True, text=True)
    return json.loads(p.stdout) if p.returncode == 0 else {"error": p.stderr[-300:]}


def last_trace(d):
    """Keep only the last update of the trace."""
    d = dict(d)
    if d.get("trace"):
        d["trace"] = d["trace"][-1:]
    return d


# ------------------------------------------------------------------ 1. coverage
COVER_SHAPES = {(2, 4): [120, 250], (2, 6): [60, 100], (3, 3): [60, 120], (3, 4): [40, 60], (4, 4): [25, 35]}
COVER_TARGETS = [0.5, 0.2, 0.1, 0.05, 0.02, 0.01, 1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8]
COVER_SETS = 4  # sets of totals per shape
COVER_PATTERNS = 2  # patterns per set of totals: for each target, the first one whose path reaches it


def cover_shape(shape, seed, done, out):
    import exactcounts as ec
    r, c = shape
    rng = np.random.default_rng(seed)
    nlist = COVER_SHAPES[shape]
    sets = 0
    attempts = 0
    while sets < (1 if QUICK else COVER_SETS) and attempts < 40:
        attempts += 1
        N = int(rng.integers(nlist[0], nlist[1] + 1))
        R, C = margins(r, c, N, rng)
        E = Enumerator(R, C, 2_000_000)
        if "error" in E.head or E.head["ntables"] < 5000:
            E.close()
            continue
        sets += 1
        paths = [pattern(R, C, rng) for _ in range(COVER_PATTERNS)]
        for stat in ("chisq", "prob"):
            for target in (COVER_TARGETS[::3] if QUICK else COVER_TARGETS):
                key = f"cover|{r}x{c}|{R}|{C}|{stat}|{target}"
                if key in done:
                    continue
                for k, (e, z) in enumerate(paths):
                    found = tables_on_path(R, C, e, z, lambda x: math.log(max(E.query(x)[stat]["p"], 1e-300)), target)
                    if found is not None:
                        break
                if found is None:
                    save(out, {"key": key, "skipped": "the end of the paths is above the target"})
                    continue
                x, _ = found
                q = E.query(x)[stat]
                lib = ec.table_test(x.tolist(), stat)
                d = {"key": key, "shape": [r, c], "R": R, "C": C, "N": N, "ntables": E.head["ntables"],
                     "total_mass": E.head["total_mass"], "stat": stat, "target": target, "pattern": k,
                     "table": x.tolist(), "enum": q, "lib_p": lib.pvalue, "lib_exact": lib.exact,
                     "lib": last_trace(run_job("lib", x, stat, 20, young_frac=1.0)),
                     "stress": last_trace(run_job("stress", x, stat, 20, young_frac=1.0, rel_goal=1e-3, fourier_min=0))}
                save(out, d)
        E.close()
    return shape


def part_cover(meta):
    out = RES / "cover.jsonl"
    done = load(out)
    t0 = time.time()
    meta["cover"] = {"uptime_start": uptime(), "workers": WORKERS}
    with ThreadPoolExecutor(WORKERS) as ex:
        for k, shape in enumerate(ex.map(lambda a: cover_shape(*a, done, out),
                                         [(s, 100 + i) for i, s in enumerate(COVER_SHAPES)])):
            print(f"cover {shape}: {time.time() - t0:.0f} s", flush=True)
    meta["cover"].update(uptime_end=uptime(), seconds=time.time() - t0)


# ------------------------------------------------------------------ the tables of parts 2 and 3
def find_t(R, C, e, z, stat, target):
    """The table on the path with the asymptotic p nearest to the target."""
    return tables_on_path(R, C, e, z, lambda x: asym_logp(x, stat), target, iters=30)


def near_target(R, C, e, z, stat, target, key, budget=3.0):
    """A table with p near the target (about 0.05): asymptotic p first, then up to 3 corrections of t with
    the middle of the Fourier interval (budget seconds)."""
    found = find_t(R, C, e, z, stat, target)
    if found is None:
        return None, None
    x, _ = found
    hist = []
    goal = target
    for _ in range(3):
        d = run_job(key, x, stat, budget)
        lo, hi = max(d["young"]["lo"], d["fourier"]["lo"]), min(d["young"]["hi"], d["fourier"]["hi"])
        hist.append([lo, hi])
        if not (hi - lo < 0.2 * hi):
            break
        mid = math.sqrt(max(lo, 1e-300) * hi)
        if abs(math.log(mid / target)) < math.log(1.4):
            break
        goal = goal * target / mid  # the asymptotic p is off by mid / goal
        found = find_t(R, C, e, z, stat, goal)
        if found is None:
            break
        x, _ = found
    return x, hist


# ------------------------------------------------------------------ 2. width against time
# beyond the 10-s frontier of the exact search (experiments/bench/results/frontier_max_n_10s.json)
WIDTH_CASES = [((3, 6), 1500), ((3, 6), 3000), ((4, 5), 500), ((4, 5), 1000), ((4, 6), 400), ((4, 6), 800),
               ((5, 5), 300), ((5, 5), 600), ((6, 6), 150), ((6, 6), 300), ((6, 6), 1000), ((8, 8), 400)]
BUDGETS = [0.01, 0.03, 0.1, 0.3, 1, 3, 10, 30]


def width_case(case, stat, seed, done, out):
    (r, c), N = case
    rng = np.random.default_rng(seed)
    R, C = margins(r, c, N, rng)
    e, z = pattern(R, C, rng)
    key0 = f"width|{r}x{c}|{N}|{stat}"
    if key0 + "|table" in done:
        x = np.array(done[key0 + "|table"]["table"])
    else:
        x, hist = near_target(R, C, e, z, stat, 0.05, key0)
        save(out, {"key": key0 + "|table", "shape": [r, c], "N": N, "R": R, "C": C, "stat": stat,
                   "table": None if x is None else x.tolist(), "search": hist})
        if x is None:
            return
    for b in (BUDGETS[::2] if QUICK else BUDGETS):
        key = f"{key0}|{b}"
        if key in done:
            d = done[key]
        else:
            d = run_job("w", x, stat, b, rel_goal=0.0)
            d.update(key=key, shape=[r, c], N=N, table=x.tolist(), budget=b)
            save(out, d)
        if d.get("plan", {}).get("too_large"):
            break  # only Young's bound: the other budgets give the same


def part_width(meta):
    out = RES / "width.jsonl"
    done = load(out)
    t0 = time.time()
    meta["width"] = {"uptime_start": uptime(), "workers": WORKERS}
    cases = WIDTH_CASES[:3] if QUICK else WIDTH_CASES
    jobs = [(case, stat, 200 + 2 * i + s) for i, case in enumerate(cases) for s, stat in enumerate(("chisq", "prob"))]
    # the large runs first
    jobs.sort(key=lambda j: -j[0][1] * j[0][0][0] * j[0][0][1])
    with ThreadPoolExecutor(WORKERS) as ex:
        list(ex.map(lambda a: (width_case(*a, done, out), print(f"width {a[0]} {a[1]}: {time.time() - t0:.0f} s",
                                                                 flush=True)), jobs))
    meta["width"].update(uptime_end=uptime(), seconds=time.time() - t0)


# ------------------------------------------------------------------ 3. decisions at alpha = 0.05
# (shape, N where the exact search takes about a second or less, N beyond the 10-s frontier)
DECIDE_SHAPES = {(3, 6): (400, 1500), (4, 5): (180, 600), (4, 6): (130, 450), (5, 5): (100, 350), (6, 6): (55, 160)}
EXACT_SECONDS = 30  # time limit of the exact search (medium N)
FAR = [1e-3, 1e-6, 1e-12]
NEAR_N = 6  # targets log-uniform in [0.01, 0.2]


def decide_case(shape, N, size, stat, seed, done, out):
    r, c = shape
    rng = np.random.default_rng(seed)
    R, C = margins(r, c, N, rng)
    paths = [pattern(R, C, rng) for _ in range(2)]
    near = list(np.exp(rng.uniform(math.log(0.01), math.log(0.2), NEAR_N)))
    for q, (band, target) in enumerate([("near", t) for t in near] + [(f"{t:g}", t) for t in FAR]):
        key = f"decide|{r}x{c}|{N}|{stat}|{band}|{target:.6g}"
        if key in done:
            continue
        e, z = paths[q % 2]
        found = find_t(R, C, e, z, stat, target)
        if found is None:
            save(out, {"key": key, "skipped": "the end of the path is above the target"})
            continue
        x, alp = found
        young = run_job("y", x, stat, 600, young_frac=1.0, fourier_min=2.0)  # Young's bound alone (no Fourier)
        runs = {str(b): last_trace(run_job("d", x, stat, b)) for b in (1, 10)}
        d = {"key": key, "shape": [r, c], "N": N, "size": size, "R": R, "C": C, "stat": stat, "band": band,
             "target": target, "table": x.tolist(), "asym_p": math.exp(alp), "young": young, "runs": runs}
        if size == "medium":  # the exact p of the library (exact search, at most EXACT_SECONDS)
            d["exact"] = exact_search(x, stat, EXACT_SECONDS)
        save(out, d)


def part_decide(meta):
    out = RES / "decide.jsonl"
    done = load(out)
    t0 = time.time()
    meta["decide"] = {"uptime_start": uptime(), "workers": WORKERS}
    shapes = dict(list(DECIDE_SHAPES.items())[:2]) if QUICK else DECIDE_SHAPES
    jobs = []
    for i, (shape, ns) in enumerate(shapes.items()):
        for k, (size, N) in enumerate(zip(("medium", "large"), ns)):
            for s, stat in enumerate(("chisq", "prob")):
                jobs.append((shape, N, size, stat, 300 + 4 * i + 2 * k + s))
    jobs.sort(key=lambda j: -j[1] * j[0][0] * j[0][1])
    with ThreadPoolExecutor(WORKERS) as ex:
        list(ex.map(lambda a: (decide_case(*a, done, out), print(f"decide {a[0]} N={a[1]} {a[3]}: "
                                                                  f"{time.time() - t0:.0f} s", flush=True)), jobs))
    meta["decide"].update(uptime_end=uptime(), seconds=time.time() - t0)


def main():
    RES.mkdir(exist_ok=True)
    build()
    mp = RES / "meta.json"
    meta = json.loads(mp.read_text()) if mp.exists() else {}
    meta.update(machine=subprocess.run(["uname", "-mrs"], capture_output=True, text=True).stdout.strip(), quick=QUICK)
    for part in PARTS:
        {"cover": part_cover, "width": part_width, "decide": part_decide}[part](meta)
        mp.write_text(json.dumps(meta, indent=1) + "\n")


if __name__ == "__main__":
    main()
