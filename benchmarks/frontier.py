"""Time against n, and the largest n solved within a budget, for every test and tool.

For each (family, shape, tool), n starts at N0 and doubles while the median
time over DRAWS cases stays within BUDGET and the tool succeeds; then a
bisection between the last n that worked and the first that did not
(BISECT steps). Every point is written to results/frontier.jsonl (one line per
point, with the p-values of each draw, and the time limit of a call), so the run
can stop and restart: points already in the file are not computed again, except
a point that failed with a shorter limit (the 1 s search stops a call after 10 s,
the 10 s search after 15 s).

usage: python3 benchmarks/frontier.py [--jobs 6] [--only gof,t2k] [--budget 1]
"""
import argparse
import json
import math
import os
import statistics
import sys
from concurrent.futures import ProcessPoolExecutor

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from tools import CALL_LIMIT, make_case, run_tool  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results", "frontier.jsonl")
DRAWS = 3
BISECT = 4
LIMIT = CALL_LIMIT
N0 = 16
NMAX = {"gof": 10**7, "t2k": 10**7, "rxc": 10**6, "ranks": 10**7, "ks1": 10**7, "ks2": 10**7, "barnard": 10**7}
SHAPES = {
    "gof": [3, 4, 5, 6, 8, 10, 12, 16, 20],
    "t2k": [2, 3, 4, 5, 6, 8, 10, 12, 16, 20],
    "rxc": [(3, 3), (3, 4), (3, 5), (3, 6), (3, 8), (3, 10), (4, 4), (4, 5), (4, 6), (5, 5), (5, 6), (6, 6)],
    "ranks": [3, 5, 7, 10, 15, 20, 30, 50],
    "ks1": [5, 10, 20, 50],
    "ks2": [5, 10, 20, 50],
    "barnard": [2],
}


def key(fam, shape, tool, n):
    return f"{fam}|{json.dumps(shape)}|{tool}|{n}"


def load():
    done = {}
    if os.path.exists(OUT):
        for line in open(OUT):
            d = json.loads(line)
            done[key(d["family"], d["shape"], d["tool"], d["n"])] = d
    return done


def point(fam, shape, tool, n, done):
    k = key(fam, shape, tool, n)
    if k in done and (done[k]["status"] == "ok" or done[k].get("limit", CALL_LIMIT) >= LIMIT):
        return done[k]
    runs = [run_tool(fam, tool, make_case(fam, shape, n, seed), LIMIT) for seed in range(DRAWS)]
    ok = [r for r in runs if r["status"] == "ok"]
    d = dict(family=fam, shape=shape, tool=tool, n=n,
             status="ok" if len(ok) == DRAWS else (runs[0]["status"] if not ok else "partial"),
             t=statistics.median(r["t"] for r in ok) if len(ok) == DRAWS else None,
             p=[r["p"] for r in runs], statuses=[r["status"] for r in runs], limit=LIMIT)
    if any(r.get("name") for r in runs):  # two existing tools: which one was faster
        d["names"] = [r.get("name") for r in runs]
    with open(OUT, "a") as f:
        f.write(json.dumps(d) + "\n")
    done[k] = d
    return d


def good(d, budget):
    return d["status"] == "ok" and d["t"] <= budget


def search(args):
    global LIMIT
    fam, shape, tool, budget = args
    LIMIT = max(CALL_LIMIT, 1.5 * budget)  # a call may run a little past the budget
    done = load()
    n, last_good, first_bad = N0, None, None
    while n <= NMAX[fam]:
        d = point(fam, shape, tool, n, done)
        if good(d, budget):
            last_good, n = n, 2 * n
        else:
            first_bad = n
            break
    if last_good is not None and first_bad is not None:
        lo, hi = last_good, first_bad
        for _ in range(BISECT):
            mid = int(round(math.sqrt(lo * hi)))
            if mid in (lo, hi):
                break
            if good(point(fam, shape, tool, mid, done), budget):
                lo = mid
            else:
                hi = mid
        last_good = lo
    return dict(family=fam, shape=shape, tool=tool, budget=budget, max_n=last_good,
                capped=first_bad is None)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--only", default="")
    ap.add_argument("--budget", type=float, default=1.0)
    a = ap.parse_args()
    fams = a.only.split(",") if a.only else list(SHAPES)
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    tasks = [(f, s, t, a.budget) for f in fams for s in SHAPES[f] for t in ("ours", "existing")]
    res = []
    with ProcessPoolExecutor(a.jobs) as ex:
        for r in ex.map(search, tasks):
            print(json.dumps(r), flush=True)
            res.append(r)
    lines = {}  # one line per point: a point computed again replaces the old one
    for line in open(OUT):
        d = json.loads(line)
        lines[key(d["family"], d["shape"], d["tool"], d["n"])] = line
    with open(OUT, "w") as f:
        f.writelines(lines.values())
    path = os.path.join(os.path.dirname(OUT), f"frontier_max_n_{a.budget:g}s.json")
    old = json.load(open(path)) if os.path.exists(path) else []
    new = {(r["family"], json.dumps(r["shape"]), r["tool"]) for r in res}
    keep = [r for r in old if (r["family"], json.dumps(r["shape"]), r["tool"]) not in new]
    with open(path, "w") as f:  # results of the families not run this time are kept
        json.dump(keep + res, f, indent=1)


if __name__ == "__main__":
    main()
