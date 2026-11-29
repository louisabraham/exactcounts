"""Summary of results/*.jsonl of bench_tails: a table of median times
(direct / update) per family, shape, target p and n, the ratio, and the
growth exponent in n of each method (least squares of log t on log n, for
n >= 1e4, the points that both methods timed).
usage: python summary.py [results/*.jsonl]"""
import glob
import json
import math
import sys
from collections import defaultdict


def fmt(t):
    if t <= 0:
        return "-"
    if t < 1e-3:
        return f"{t * 1e6:.0f}us"
    if t < 1:
        return f"{t * 1e3:.1f}ms"
    return f"{t:.1f}s"


def slope(pts):
    pts = [(math.log(n), math.log(t)) for n, t in pts if t > 0 and n >= 1e4]
    if len(pts) < 3:
        return float("nan")
    mx = sum(x for x, _ in pts) / len(pts)
    my = sum(y for _, y in pts) / len(pts)
    return sum((x - mx) * (y - my) for x, y in pts) / sum((x - mx) ** 2 for x, _ in pts)


def main():
    files = sys.argv[1:] or sorted(glob.glob("results/*.jsonl"))
    rows = [json.loads(line) for f in files for line in open(f) if line.strip()]
    series = defaultdict(list)
    for r in rows:
        series[(r["family"], r["shape"], r["target"])].append(r)
    worst = 0.0
    for r in rows:
        a, b = r["p_direct"], r["p_update"]
        if a > 0 and r["t_direct"] > 0:
            worst = max(worst, abs(a - b) / a)
    print(f"largest relative difference of the p-values: {worst:.2g}\n")
    for key in sorted(series):
        s = sorted(series[key], key=lambda r: r["n"])
        print(f"## {key[0]} {key[1]} target p {key[2]:g}")
        print("n        p        direct   update   direct/update")
        for r in s:
            ratio = r["t_direct"] / r["t_update"] if r["t_direct"] > 0 and r["t_update"] > 0 else float("nan")
            print(f"{r['n']:<8} {r['p_update']:<8.1e} {fmt(r['t_direct']):<8} {fmt(r['t_update']):<8} {ratio:.2f}")
        both = [r for r in s if r["t_direct"] > 0 and r["t_update"] > 0]
        print(f"exponent (n >= 1e4): direct {slope([(r['n'], r['t_direct']) for r in both]):.2f}, "
              f"update {slope([(r['n'], r['t_update']) for r in both]):.2f}\n")


if __name__ == "__main__":
    main()
