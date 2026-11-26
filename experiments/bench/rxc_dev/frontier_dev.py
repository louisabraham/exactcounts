"""Largest n solved in 1 s and in 10 s, r x c tables, our C++ code against R fisher.test.

Cases: make_case("rxc", (r, c), n, seed) (2 x k: make_case("t2k", k, ...)),
seeds 0..DRAWS-1; a point is solved when all draws succeed and the median
time is within the budget. One call is stopped after LIMIT = 15 s. n doubles
from N0 while the point is solved in 10 s, then a bisection (BISECT steps,
geometric) finds each frontier. Points go to results/points.jsonl (resumable).
The time of a point does not depend on the budget, so both budgets use the
same points.

Tools: "fisher" = fisher.test(m, workspace = 2e8) in Rscript (timed inside R);
"ours:<method>" = ./bench_rxc <method> (timed inside the C++ harness).

usage: python3 frontier_dev.py --tools fisher --shapes 3x3,3x4 [--budgets 1,10]
"""
import argparse
import json
import math
import os
import statistics
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
from tools import R_BENCH, _rvec, make_case  # noqa: E402

OUT = os.path.join(HERE, "results", "points.jsonl")
DRAWS = 3
BISECT = 4
LIMIT = 15.0
N0 = 16
NMAX = 1 << 22
BIN = os.path.join(HERE, "bench_rxc")


def case_table(shape, n, seed):
    if shape[0] == 2 and len(shape) == 3:  # ("2xk", k): family t2k
        c = make_case("t2k", shape[1], n, seed)
        return [c["x"], c["y"]]
    return make_case("rxc", tuple(shape), n, seed)["table"]


def run_fisher(t, stat):
    assert stat == "prob"
    m = "rbind(" + ",".join(_rvec(r) for r in t) + ")"
    code = f"m <- {m}\n" + R_BENCH + f"""
setTimeLimit(elapsed = {LIMIT:.0f})
res <- tryCatch(paste("OK", paste(sprintf("%.17g", bench(function() fisher.test(m, workspace = 2e8)$p.value)), collapse = " ")),
                error = function(e) paste("ERR", gsub("[ \\n]", "_", conditionMessage(e))))
setTimeLimit()
cat(res, "\\n")"""
    try:
        o = subprocess.run(["Rscript", "--vanilla", "-e", code], capture_output=True, text=True, timeout=LIMIT + 5)
    except subprocess.TimeoutExpired:
        return dict(status="timeout")
    w = o.stdout.split()
    if not w:
        return dict(status="error", msg=o.stderr[-200:])
    if w[0] == "ERR":
        msg = " ".join(w[1:])
        return dict(status="timeout" if ("time limit" in msg or "elapsed" in msg) else "error", msg=msg[:200])
    return dict(status="ok", p=float(w[1]), t=float(w[2]))


def run_ours(method, t, stat):
    inp = f"{len(t)} {len(t[0])}\n" + "\n".join(" ".join(map(str, r)) for r in t) + "\n"
    try:
        o = subprocess.run([BIN, method, stat, str(LIMIT)], input=inp, capture_output=True, text=True,
                           timeout=LIMIT + 5)
    except subprocess.TimeoutExpired:
        return dict(status="timeout")
    w = o.stdout.split()
    if not w:
        return dict(status="error", msg=o.stderr[-200:])
    if w[0] != "OK":
        return dict(status="timeout" if w[0] == "TIMEOUT" else "error", msg=" ".join(w)[:200])
    return dict(status="ok", p=float(w[1]), t=float(w[2]))


def run_tool(tool, t, stat):
    return run_fisher(t, stat) if tool == "fisher" else run_ours(tool.split(":", 1)[1], t, stat)


def load():
    done = {}
    if os.path.exists(OUT):
        for line in open(OUT):
            d = json.loads(line)
            done[(d["shape"], d["tool"], d["stat"], d["n"])] = d
    return done


def point(shape, tool, stat, n, done):
    k = (shape, tool, stat, n)
    if k in done:
        return done[k]
    runs = []
    for seed in range(DRAWS):
        r = run_tool(tool, case_table(parse(shape), n, seed), stat)
        runs.append(r)
        if r["status"] != "ok" or r["t"] > 10:  # the point is not solved in 10 s: stop
            break
    ok = [r for r in runs if r["status"] == "ok"]
    d = dict(shape=shape, tool=tool, stat=stat, n=n,
             t=statistics.median(r["t"] for r in ok) if len(ok) == DRAWS else None,
             p=[r.get("p") for r in runs], statuses=[r["status"] for r in runs])
    with open(OUT, "a") as f:
        f.write(json.dumps(d) + "\n")
    done[k] = d
    print(json.dumps(d), flush=True)
    return d


def parse(shape):
    if shape.startswith("2xk"):
        return (2, int(shape[3:]), "t2k")
    return tuple(int(v) for v in shape.split("x"))


def good(d, budget):
    return d["t"] is not None and d["t"] <= budget


def search(shape, tool, stat, budgets, done):
    n, pts = N0, []
    while n <= NMAX:
        d = point(shape, tool, stat, n, done)
        pts.append(d)
        if not good(d, max(budgets)):
            break
        n *= 2
    res = {}
    for b in budgets:
        lo = max([d["n"] for d in pts if good(d, b)], default=None)
        hi = min([d["n"] for d in pts if not good(d, b) and (lo is None or d["n"] > lo)], default=None)
        if lo is not None and hi is not None:
            for _ in range(BISECT):
                mid = int(round(math.sqrt(lo * hi)))
                if mid in (lo, hi):
                    break
                if good(point(shape, tool, stat, mid, done), b):
                    lo = mid
                else:
                    hi = mid
        res[b] = lo
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tools", default="fisher")
    ap.add_argument("--shapes", default="3x3,3x4,3x5,3x6,3x8,3x10,4x4,4x5,4x6,5x5,5x6,6x6,2xk12,2xk16,2xk20")
    ap.add_argument("--budgets", default="1,10")
    ap.add_argument("--stat", default="prob")
    a = ap.parse_args()
    budgets = [float(b) for b in a.budgets.split(",")]
    done = load()
    for shape in a.shapes.split(","):
        for tool in a.tools.split(","):
            r = search(shape, tool, a.stat, budgets, done)
            line = dict(shape=shape, tool=tool, stat=a.stat, max_n={f"{b:g}s": v for b, v in r.items()})
            print("FRONTIER", json.dumps(line), flush=True)
            with open(os.path.join(HERE, "results", "frontier.jsonl"), "a") as f:
                f.write(json.dumps(line) + "\n")


if __name__ == "__main__":
    main()
