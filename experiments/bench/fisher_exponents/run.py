"""Time of fisher.test against N for many r x c shapes, to fit the exponent of its time.

Protocol of paper/methods.tex, Section 5.1 (experiments/bench/tools.py): rows with equal totals,
column probabilities proportional to 1 + c/k; of 9 draws under the null, the one with the median
statistic; the median time over 3 cases; one call per process, stopped after 10 s; fisher.test
with the smallest workspace from 2e5 to 2e9 that works.

Grid of N: N = round(2^(j/4)), 4 points per doubling. For each shape: N doubles from 16 while the
time is below 1 ms and the point works; then N goes up in quarter steps from half the last N,
until a point fails (an error or a time-out in one of its 3 cases) or its median time is above 10 s.

2 x k shapes use the family "t2k" (shape k) and the other shapes the family "rxc", as
experiments/bench/frontier.py does, so the cases are the same. Points already in
experiments/bench/results/frontier.jsonl are not run again. New points go to
results/points.jsonl, one line per point, so the run can stop and restart. A point with an error
has the message of fisher.test ("error_msg", as experiments/bench/frontier_errors.py gets it).
For each shape, one stored point (the doubling point with the largest time from 10 ms to 1 s)
is timed again ("recheck": true), to compare the load of this run with the stored run.

usage: python3 experiments/bench/fisher_exponents/run.py [--jobs 4] [--only 2x3,4x4]
"""
import argparse
import json
import os
import statistics
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed

HERE = os.path.dirname(os.path.abspath(__file__))
BENCH = os.path.dirname(HERE)
sys.path.insert(0, BENCH)
from frontier_errors import fisher_message  # noqa: E402
from tools import make_case, run_tool  # noqa: E402

OUT = os.path.join(HERE, "results", "points.jsonl")
STORED = os.path.join(BENCH, "results", "frontier.jsonl")
DRAWS = 3
LIMIT = 10.0       # seconds: time limit of one call, and largest median time of a point
T_FINE = 1e-3      # quarter steps from the doubling point below the first time above this
J0 = 16            # N = 2^(J0/4) = 16
# the shapes asked first, then the shapes that are cheap to add (more values of (r-1)(c-1))
SHAPES = [(2, 3), (2, 4), (2, 5), (2, 6), (2, 8), (2, 10), (3, 3), (3, 4), (3, 5), (3, 6), (4, 4), (4, 5), (5, 5),
          (2, 7), (2, 9), (2, 12), (2, 16), (2, 20), (3, 7), (3, 8), (3, 10), (4, 6), (5, 6), (6, 6)]


def grid(j):
    return int(round(2 ** (j / 4)))


def fam_shape(r, c):
    return ("t2k", c) if r == 2 else ("rxc", [r, c])


def load_stored():
    """(family, shape, n) -> point of experiments/bench/results/frontier.jsonl, existing tool."""
    out = {}
    for line in open(STORED):
        d = json.loads(line)
        if d["tool"] == "existing" and d["family"] in ("t2k", "rxc"):
            out[(d["family"], json.dumps(d["shape"]), d["n"])] = d
    return out


def load_new():
    out = {}
    if os.path.exists(OUT):
        for line in open(OUT):
            d = json.loads(line)
            if not d.get("recheck"):
                out[(d["family"], json.dumps(d["shape"]), d["n"])] = d
    return out


def load_avg():
    try:
        return float(subprocess.run(["sysctl", "-n", "vm.loadavg"], capture_output=True, text=True).stdout.split()[1])
    except Exception:  # noqa: BLE001
        return None


def measure(r, c, n, recheck=False):
    fam, shape = fam_shape(r, c)
    la, t0 = load_avg(), time.time()
    runs = [run_tool(fam, "existing", make_case(fam, shape, n, seed), LIMIT) for seed in range(DRAWS)]
    ok = [x for x in runs if x["status"] == "ok"]
    d = dict(family=fam, shape=shape, r=r, c=c, n=n,
             status="ok" if len(ok) == DRAWS else (runs[0]["status"] if not ok else "partial"),
             t=statistics.median(x["t"] for x in ok) if len(ok) == DRAWS else None,
             p=[x["p"] for x in runs], times=[x["t"] for x in runs], statuses=[x["status"] for x in runs],
             msgs=[x.get("msg") for x in runs], load=la, wall=round(time.time() - t0, 2),
             date=time.strftime("%Y-%m-%dT%H:%M:%S"))
    if "error" in d["statuses"]:  # the message of fisher.test at workspace 2e9 (the R process only says "Execution halted")
        case = make_case(fam, shape, n, d["statuses"].index("error"))
        d["error_msg"] = fisher_message([case["x"], case["y"]] if fam == "t2k" else case["table"])
    if recheck:
        d["recheck"] = True
    with open(OUT, "a") as f:
        f.write(json.dumps(d) + "\n")
    return d


def good(d):
    return d["status"] == "ok" and d["t"] <= LIMIT


def walk(r, c, known):
    """Measures the missing points of one shape (see the docstring of the module)."""
    fam, shape = fam_shape(r, c)
    key = json.dumps(shape)

    def get(n):
        d = known.get((fam, key, n))
        if d is None or ("error" in d["statuses"] and "error_msg" not in d):  # an error with no message: run again
            known[(fam, key, n)] = measure(r, c, n)
        return known[(fam, key, n)]

    st = [d for (f, k, n), d in known.items() if f == fam and k == key and d.get("tool") == "existing"
          and n & (n - 1) == 0 and d["status"] == "ok" and 1e-2 <= d["t"] <= 1.0]
    done = os.path.exists(OUT) and any(json.loads(x).get("recheck") and json.loads(x)["family"] == fam
                                       and json.dumps(json.loads(x)["shape"]) == key for x in open(OUT))
    if st and not done:  # recheck of one stored point
        measure(r, c, max(st, key=lambda d: d["t"])["n"], recheck=True)
    j = J0
    while True:  # doubling while the time is below T_FINE
        d = get(grid(j))
        if not good(d) or d["t"] >= T_FINE:
            break
        j += 4
    j = max(J0, j - 4)
    while good(get(grid(j))):
        j += 1


def task(rc):
    r, c = rc
    known = {**load_stored(), **load_new()}
    t0 = time.time()
    walk(r, c, known)
    return r, c, round(time.time() - t0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--only", default="")
    a = ap.parse_args()
    shapes = [tuple(map(int, s.split("x"))) for s in a.only.split(",")] if a.only else SHAPES
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with ProcessPoolExecutor(a.jobs) as ex:
        futs = [ex.submit(task, s) for s in shapes]
        for f in as_completed(futs):
            r, c, s = f.result()
            print(f"{time.strftime('%H:%M:%S')} {r}x{c} done in {s} s", flush=True)


if __name__ == "__main__":
    main()
