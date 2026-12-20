#!/usr/bin/env python3
"""Fitted exponents of the time of fisher.test (network algorithm) for many r x c shapes, and how
they grow with the number of free cells d = (r - 1)(c - 1).

Reads benchmarks/results/frontier.jsonl (fisher.test points of the benchmark),
benchmarks/results/frontier_errors.json (the messages of the stored errors) and
benchmarks/fisher_exponents/results/points.jsonl (the points of the grid N = round(2^(j/4)),
written by run.py there); writes generated/numbers_fisher_exponents.tex (macros \\Fe..., text or math mode).

Fit, the rule of benchmark.py on a grid 4 times finer: the points of the grid before the first
point that fails, with a median time of at least 1 ms, and N at least 1/16 of the largest N of these
points (benchmark.py: the 5 largest powers of 2). Least squares of log t on log N, at least 3
points. A second fit, with a time of at least 10 ms and no limit on N, is printed as a check.

The exponent against d: a least-squares line on the shapes where fisher.test reaches a mean count per
cell N / rc of at least CELL_MIN = 10 in 10 s. For the larger shapes, the time limit stops it at 1 to
10 counts per cell, and their exponents are below d/2 (the exponent of pruned enumeration): they fall
off the line. A line on all the shapes is printed as a check.
"""
import json
import math
from collections import defaultdict
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[2]
RES = REPO / "benchmarks" / "results"
NEW = REPO / "benchmarks" / "fisher_exponents" / "results" / "points.jsonl"
OUT = REPO / "paper" / "generated" / "numbers_fisher_exponents.tex"
LIMIT = 10.0
T_MIN = 1e-3
SPAN = 16
CELL_MIN = 10  # the line of the exponent against d: shapes that reach N / rc >= CELL_MIN in 10 s
WORDS = {2: "Two", 3: "Three", 4: "Four", 5: "Five", 6: "Six", 7: "Seven", 8: "Eight", 9: "Nine", 10: "Ten",
         12: "Twelve", 16: "Sixteen", 20: "Twenty"}
GRID = {int(round(2 ** (j / 4))) for j in range(16, 100)}


def rc(d):
    return (2, d["shape"]) if d["family"] == "t2k" else tuple(d["shape"])


def load():
    """(r, c) -> {N: point}, the grid points only; and the rechecks."""
    pts, rechecks = defaultdict(dict), []
    for line in open(RES / "frontier.jsonl"):
        d = json.loads(line)
        if d["tool"] == "existing" and d["family"] in ("t2k", "rxc") and d["n"] in GRID:
            pts[rc(d)][d["n"]] = d
    stored = {k: dict(v) for k, v in pts.items()}
    shapes = set()
    for line in open(NEW):
        d = json.loads(line)
        shapes.add(rc(d))
        if d.get("recheck"):
            rechecks.append((d, stored[rc(d)][d["n"]]))
        else:
            pts[rc(d)][d["n"]] = d
    return {s: pts[s] for s in shapes}, rechecks


def stored_messages():
    path = RES / "frontier_errors.json"
    if not path.exists():
        return {}
    return {(tuple(d["shape"]) if d["family"] == "rxc" else (2, d["shape"]), d["n"]): d["message"]
            for d in json.load(open(path))}


def stop_reason(d, msgs, shape):
    """Why the walk stops at the point d: "time" or the kind of the error of fisher.test."""
    if "error" not in d["statuses"]:
        return "time"
    m = d.get("error_msg") or msgs.get((shape, d["n"]), "")
    for k, v in (("FEXACT error 501", "FEXACT error 501"), ("integer overflow", "integer overflow"),
                 ("workspace", "workspace"), ("LDKEY", "workspace"), ("LDSTP", "workspace")):
        if k in m:
            return v
    return "error: " + m[:60]


def walk(ps):
    """The good points of the grid before the first bad one, and the first bad one (or None)."""
    good = []
    for n in sorted(ps):
        d = ps[n]
        if d["status"] != "ok" or d["t"] > LIMIT:
            return good, d
        good.append(d)
    return good, None


def fit(ds):
    if len(ds) < 3:
        return None
    x, y = np.log([d["n"] for d in ds]), np.log([d["t"] for d in ds])
    a, b = np.polyfit(x, y, 1)
    res = y - (a * x + b)
    se = math.sqrt((res ** 2).sum() / (len(x) - 2) / ((x - x.mean()) ** 2).sum()) if len(x) > 2 else float("nan")
    return dict(a=float(a), se=se, rms=float(np.sqrt((res ** 2).mean())), n=len(ds), lo=ds[0]["n"], hi=ds[-1]["n"])


def fit_points(good, t_min=T_MIN, span=SPAN):
    ds = [d for d in good if d["t"] >= t_min]
    if span and ds:
        ds = [d for d in ds if d["n"] * span >= ds[-1]["n"]]
    return ds


def num(n):
    return f"{n:,}".replace(",", "\\,")


def exponents():
    """(r, c) -> fitted exponent of fisher.test on the fine grid; used by benchmark.py, so that the
    paper gives one exponent per shape (Table tab:exponents and the text)."""
    if not NEW.exists():
        return {}
    pts, _ = load()
    out = {}
    for s, ps in pts.items():
        f = fit(fit_points(walk(ps)[0]))
        if f:
            out[s] = f["a"]
    return out


def main():
    pts, rechecks = load()
    msgs = stored_messages()
    M = []

    def put(name, value, what):
        assert name.isalpha(), name
        M.append(f"\\newcommand{{\\Fe{name}}}{{{value}}} % {what}")

    rows = []
    print(f"{'shape':>6} {'d':>3} {'N range':>14} {'exp':>5} {'se':>5} {'rms':>5} {'pts':>3} "
          f"{'exp10ms':>7} {'range10ms':>12}  stop")
    for (r, c) in sorted(pts, key=lambda s: ((s[0] - 1) * (s[1] - 1), s)):
        good, bad = walk(pts[(r, c)])
        f = fit(fit_points(good))
        f10 = fit(fit_points(good, 1e-2, None))
        stop = ("N = %d: %s" % (bad["n"], stop_reason(bad, msgs, (r, c)))) if bad else "none"
        d = (r - 1) * (c - 1)
        rows.append(dict(r=r, c=c, d=d, fit=f, fit10=f10, stop=stop, bad=bad))
        fs = f"{f['lo']:>6}-{f['hi']:<7} {f['a']:5.2f} {f['se']:5.2f} {f['rms']:5.2f} {f['n']:3d}" if f else f"{'':14} {'--':>5}"
        f10s = f"{f10['a']:7.2f} {f10['lo']:>5}-{f10['hi']:<6}" if f10 else f"{'--':>7} {'':12}"
        print(f"{r}x{c:<4} {d:3d} {fs} {f10s}  {stop}")
        if f:
            nm = WORDS[r] + WORDS[c]
            put(nm, f"{f['a']:.1f}", f"fitted exponent of N of the time of fisher.test, {r} x {c} tables (d = {d}), "
                f"{f['n']} points, standard error {f['se']:.2f}")
            put(nm + "Nlo", num(f["lo"]), "the same: smallest N of the fit")
            put(nm + "Nhi", num(f["hi"]), "the same: largest N of the fit")
    ok = [x for x in rows if x["fit"]]
    put("Shapes", len(ok), "shapes with a fitted exponent of fisher.test")
    put("Dlo", min(x["d"] for x in ok), "smallest d = (r - 1)(c - 1) of these shapes")
    put("Dhi", max(x["d"] for x in ok), "largest d of these shapes")
    put("ExpLo", f"{min(x['fit']['a'] for x in ok):.1f}", "smallest fitted exponent")
    put("ExpHi", f"{max(x['fit']['a'] for x in ok):.1f}", "largest fitted exponent")
    # the exponent against d: a least-squares line on the shapes where fisher.test reaches CELL_MIN counts
    # per cell (N / rc) in 10 s; d/2 is the exponent of pruned enumeration
    for x in ok:
        x["cells"] = x["fit"]["hi"] / (x["r"] * x["c"])
    big = [x for x in ok if x["cells"] >= CELL_MIN]
    small = [x for x in ok if x["cells"] < CELL_MIN]

    def line(xs, label):
        d = np.array([x["d"] for x in xs], float)
        e = np.array([x["fit"]["a"] for x in xs])
        a, b = np.polyfit(d, e, 1)
        res = e - (a * d + b)
        r2 = 1 - (res ** 2).sum() / ((e - e.mean()) ** 2).sum()
        print(f"\n{label}: {len(xs)} shapes, d = {d.min():.0f} to {d.max():.0f}: exponent = {a:.3f} d + {b:.2f}, "
              f"R^2 = {r2:.3f}, rms residual {np.sqrt((res ** 2).mean()):.2f}, largest |residual| {np.abs(res).max():.2f}")
        for x, rr in zip(xs, res):
            print(f"  {x['r']}x{x['c']:<3} d={x['d']:3d} N/rc={x['cells']:7.1f} exp={x['fit']['a']:5.2f} "
                  f"res={rr:+5.2f}  exp-d/2={x['fit']['a'] - x['d'] / 2:+5.2f}")
        return a, b, r2, np.abs(res).max()

    a, b, r2, rmax = line(big, f"shapes with N/rc >= {CELL_MIN} at the largest N of the fit")
    put("CellMin", CELL_MIN, "the line: shapes where fisher.test reaches this mean count per cell, N / rc, in 10 s")
    put("LineShapes", len(big), "the line: number of these shapes")
    put("LineDhi", max(x["d"] for x in big), "the line: largest d of these shapes")
    put("LineSlope", f"{a:.2f}", "the line: least-squares slope of the fitted exponent against d")
    put("LineIntercept", f"{b:.1f}", "the line: intercept")
    put("LineRsq", f"{r2:.2f}", "the line: R^2")
    put("LineResMax", f"{rmax:.1f}", "the line: largest absolute residual")
    # the cut CELL_MIN was chosen after looking at the data: the lines for two other cuts
    for cut, word in ((8, "Eight"), (15, "Fifteen")):
        xs = [x for x in ok if x["cells"] >= cut]
        a2, b2, r22, _ = line(xs, f"shapes with N/rc >= {cut}")
        put(f"Cut{word}Shapes", len(xs), f"the line with the cut {cut} counts per cell: number of shapes")
        put(f"Cut{word}Slope", f"{a2:.2f}", f"the line with the cut {cut}: slope")
        put(f"Cut{word}Intercept", f"{b2:.1f}", f"the line with the cut {cut}: intercept")
        put(f"Cut{word}Rsq", f"{r22:.2f}", f"the line with the cut {cut}: R^2")
    gap = [x["fit"]["a"] - x["d"] / 2 for x in big]
    put("HalfDGapLo", f"{min(gap):.1f}", "these shapes: fitted exponent minus d/2, smallest")
    put("HalfDGapHi", f"{max(gap):.1f}", "the same: largest")
    a, b, r2, rmax = line(ok, "all the shapes")
    put("AllRsq", f"{r2:.2f}", "a least-squares line on all the shapes: R^2")
    put("AllResMax", f"{rmax:.1f}", "the same: largest absolute residual")
    put("SmallShapes", len(small), f"shapes where fisher.test stops below {CELL_MIN} counts per cell")
    put("SmallDlo", min(x["d"] for x in small), "these shapes: smallest d")
    put("SmallExpLo", f"{min(x['fit']['a'] for x in small):.1f}", "these shapes: smallest fitted exponent")
    put("SmallExpHi", f"{max(x['fit']['a'] for x in small):.1f}", "these shapes: largest fitted exponent")
    put("SmallCellsLo", f"{min(x['cells'] for x in small):.1f}", "these shapes: N / rc at the largest N of the fit, smallest")
    put("SmallCellsHi", f"{max(x['cells'] for x in small):.1f}", "the same: largest")
    put("SmallBelowHalfD", sum(x["fit"]["a"] < x["d"] / 2 for x in small), "these shapes: number with a fitted exponent below d/2")
    # the exponents of benchmark.py (power-of-2 points of frontier.jsonl only), for comparison
    sl = json.load(open(REPO / "paper" / "generated" / "benchmark_slopes.json"))
    print("\nbenchmark.py (powers of 2 only) against this fit:")
    for x in ok:
        k = f"t2k|{x['c']}|existing" if x["r"] == 2 else f"rxc|{json.dumps([x['r'], x['c']])}|existing"
        if k in sl:
            print(f"  {x['r']}x{x['c']}: {sl[k]:.2f} -> {x['fit']['a']:.2f}")
    # the rechecks: the same stored point timed again during this run
    rat = [n["t"] / s["t"] for n, s in rechecks if n["status"] == "ok"]
    loads = [n["load"] for n in [x for x, _ in rechecks] if n.get("load")]
    if rat:
        print(f"\nrechecks: {len(rat)} points, time now / stored time {min(rat):.2f} to {max(rat):.2f} "
              f"(median {np.median(rat):.2f}); load {min(loads):.1f} to {max(loads):.1f}")
        put("RecheckLo", f"{min(rat):.2f}", "a stored point timed again during this run: time now / stored time, smallest")
        put("RecheckHi", f"{max(rat):.2f}", "the same: largest")
        put("RecheckMed", f"{np.median(rat):.2f}", "the same: median")
    allp = [p for ps in pts.values() for p in ps.values() if p.get("load") is not None]
    if allp:
        put("LoadLo", f"{min(p['load'] for p in allp):.0f}", "1-minute load average at the start of a new point: smallest (16 cores)")
        put("LoadHi", f"{max(p['load'] for p in allp):.0f}", "the same: largest")
    OUT.write_text("% written by paper/scripts/fisher_exponents.py\n" + "\n".join(M) + "\n")


if __name__ == "__main__":
    main()
