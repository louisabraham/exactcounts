#!/usr/bin/env python3
"""Numbers of Section 3.4 (dynamic programming: exact lists, Watson grid, multinomial X^2 with
equal probabilities) and of the protocol checks of Section 5.1.

Reads benchmarks/dynamic_programming/results/*.jsonl (written by run.py there);
writes generated/numbers_dynamic_programming.tex: macros \\Dp... (parts 1 to 3) and \\Pc... (part 4).
The comment of each macro says if it is for math mode.
"""
import json
import math
import statistics
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
RES = REPO / "benchmarks" / "dynamic_programming" / "results"
OUT = REPO / "paper" / "generated" / "numbers_dynamic_programming.tex"
LINES = ["% written by paper/scripts/dynamic_programming.py"]


def put(prefix, name, value, what, math_mode):
    assert name.isalpha(), name
    mode = "math mode" if math_mode else "text or math mode"
    LINES.append(f"\\newcommand{{\\{prefix}{name}}}{{{value}}} % {what} [{mode}]")


def rows(name):
    path = RES / name
    if not path.exists():
        return None
    return [json.loads(line) for line in path.read_text().splitlines() if line.strip()]


def integer(n):
    """An integer with a thin space every 3 digits: text or math mode."""
    return f"{int(n):,}".replace(",", "\\,")


def sig(x, d=2):
    """x with d significant digits, no exponent (for 0.001 <= x < 1e5)."""
    if x == 0:
        return "0"
    e = math.floor(math.log10(abs(x)))
    dec = max(0, d - 1 - e)
    return f"{x:.{dec}f}"


def ratio(x):
    return f"{x:.2f}" if x < 10 else f"{x:.0f}"


# ================================================================== part 1: CvM, exact lists
cvm = rows("cvm_lists.jsonl")


def case(kind, k, n, pi="unif"):
    out = [d for d in cvm if d["kind"] == kind and d["k"] == k and d["n"] == n and d["pi"] == pi]
    assert len(out) == 2, (kind, k, n, pi)
    for d in out:
        assert d["default"]["exact"], d["key"]  # the default call (2000 values) is exact
        assert d["direct"]["hi"] == d["default"]["p"], d["key"]  # same chain as the library
    return out


five, four = case("cvm", 5, 200), case("cvm", 4, 3000)
tables = [d for d in cvm if d["kind"] == "cvm2"]
two = case("cvm2", 5, 500)
named = five + four + tables
for d in tables:
    assert d["default"]["exact"], d["key"]
put("Dp", "CvmFiveList", integer(max(d["max_state"] for d in five)),
    "CvM, uniform pi, k = 5, n = 200, p near 0.05 and 0.5: largest exact list of one state (values)", False)
put("Dp", "CvmFiveStep", integer(max(d["max_step"] for d in five)),
    "the same: largest number of values of one step (all its states)", False)
put("Dp", "CvmFourList", integer(max(d["max_state"] for d in four)),
    "CvM, uniform pi, k = 4, n = 3000: largest exact list of one state", False)
put("Dp", "CvmFourStep", integer(max(d["max_step"] for d in four)),
    "the same: largest number of values of one step", False)
put("Dp", "CvmTwoList", integer(max(d["max_state"] for d in tables)),
    "CvM, 2 x k tables, k = 2 to 5, row totals 500 and 500: largest exact list of one state (k = 5)", False)
put("Dp", "CvmTwoStep", integer(max(d["max_step"] for d in tables)),
    "the same: largest number of values of one step", False)
put("Dp", "CvmMaxList", integer(max(d["max_state"] for d in named)),
    "the three examples (uniform pi, 2 x k tables), both p: largest exact list of one state", False)
put("Dp", "CvmMaxStep", integer(max(d["max_step"] for d in named)),
    "the three examples: largest number of values of one step", False)
put("Dp", "CvmMaxMs", sig(1e3 * max(d["seconds_default"] for d in named)),
    "the three examples: longest time of the exact p-value (ms)", False)
lin = case("cvm", 5, 200, "lin")
put("Dp", "CvmLinFiveList", integer(max(d["max_state"] for d in lin)),
    "CvM, pi_c proportional to 1 + c / k (null of Section 5), k = 5, n = 200: largest list of one state", False)
lin4 = case("cvm", 4, 3000, "lin")
put("Dp", "CvmLinMaxMs", sig(1e3 * max(d["seconds_default"] for d in lin + lin4)),
    "the same null, k = 5, n = 200 and k = 4, n = 3000: longest time (ms)", False)

# ================================================================== part 2: Watson
wat = rows("watson.jsonl")
wl = [d for d in wat if d["kind"] == "watson-lists"]
for d in wl:
    assert d["default"]["exact"] and d["default"]["method"] == "markov-chain-list-dp", d["key"]
put("Dp", "WatsonListSecLo", sig(min(d["seconds_default"] for d in wl)),
    "Watson, k = 6, n = 100, exact lists (default call), shortest time (s) over the nulls and p", False)
put("Dp", "WatsonListSecHi", sig(max(d["seconds_default"] for d in wl)),
    "the same, longest time (s)", False)
put("Dp", "WatsonListSecUnif", sig(max(d["seconds_default"] for d in wl if d["pi"] == "unif")),
    "the same, uniform pi, longest time (s)", False)
put("Dp", "WatsonListPoints", integer(max(d["max_step"] for d in wl)),
    "the same: largest number of points (A, B) of one step", False)
wg = [d for d in wat if d["kind"] == "watson-grid"]
NS = sorted({d["n"] for d in wg})


def grid(k=None, pi=None, n=None, target=None):
    return [d for d in wg if (k is None or d["k"] == k) and (pi is None or d["pi"] == pi)
            and (n is None or d["n"] == n) and (target is None or d["target"] == target)]


put("Dp", "WatsonGridNLo", integer(NS[0]), "Watson grid: smallest n of the runs", False)
put("Dp", "WatsonGridNHi", integer(NS[-1]), "Watson grid: largest n of the runs", False)
put("Dp", "WatsonGridSecLo", sig(min(d["seconds"] for d in grid(n=NS[0]))),
    "Watson grid, 1e8 cells, smallest n: shortest time (s) over the nulls and p", False)
put("Dp", "WatsonGridSecLoHi", sig(max(d["seconds"] for d in grid(n=NS[0]))),
    "the same, smallest n: longest time (s)", False)
put("Dp", "WatsonGridSecHi", sig(max(d["seconds"] for d in grid(n=NS[-1]))),
    "the same, largest n: longest time (s)", False)
put("Dp", "WatsonGridSecHiLo", sig(min(d["seconds"] for d in grid(n=NS[-1]))),
    "the same, largest n: shortest time (s)", False)
# widths: uniform pi (k = 9 and k = 12 together) and Benford's law (k = 9), at the smallest and
# the largest n, p near 0.05 and near 0.5
for name, pis in (("Unif", ("unif",)), ("Ben", ("benford",))):
    for nname, n in (("Small", NS[0]), ("Large", NS[-1])):
        for tname, tg in (("Five", 0.05), ("Half", 0.5)):
            g = [d for d in grid(n=n, target=tg) if d["pi"] in pis]
            put("Dp", f"WatsonWidth{name}{nname}{tname}", sig(max(d["width"] for d in g)),
                f"Watson grid, 1e8 cells, {pis[0]} null (k = {', '.join(str(d['k']) for d in g)}), n = {n}, "
                f"p near {tg}: largest width p_upper - p_lower", False)
put("Dp", "WatsonWidthUnifMaxFive", sig(max(d["width"] for d in grid(pi="unif", target=0.05))),
    "Watson grid, 1e8 cells, uniform null, p near 0.05, all n: largest width", False)

# ================================================================== part 3: X^2, uniform pi
mul = rows("mult_dp.jsonl")
dp = [d for d in mul if d["method_arg"] == "dp"]
mitm = [d for d in mul if d["method_arg"] == "mitm"]
for d in dp:
    assert d["status"] == "ok" and d["exact"], d["key"]
for d in mitm:
    if d["status"] == "ok":
        e = [x for x in dp if x["target"] == d["target"]][0]
        assert abs(d["p"] - e["p"]) <= 1e-10 * e["p"], d["key"]  # the same exact p-value
ok = [d for d in mitm if d["status"] == "ok"]
put("Dp", "MultDpSecLo", sig(min(d["seconds"] for d in dp)),
    "X^2, k = 10, n = 1000, uniform pi, method dp (exact): shortest time (s), p from 0.5 to 1e-6", False)
put("Dp", "MultDpSecHi", sig(max(d["seconds"] for d in dp)),
    "the same: longest time (s)", False)
big = [d for d in dp if d["target"] >= 0.05]
put("Dp", "MultDpSecHiFive", sig(max(d["seconds"] for d in big)),
    "the same, p near 0.5 and 0.05: longest time (s)", False)
put("Dp", "MultMitmSecLo", sig(min(d["seconds"] for d in ok)),
    "the same case, meet in the middle: shortest time (s)", False)
put("Dp", "MultMitmSecHi", sig(max(d["seconds"] for d in ok)),
    "meet in the middle: longest time of the runs that ended (s)", False)
put("Dp", "MultMitmLimit", sig(200), "time limit of a call (s)", False)
put("Dp", "MultMitmStops", integer(sum(d["status"] != "ok" for d in mitm)),
    "number of p values where meet in the middle did not end in the time limit", False)
sp = [[x for x in dp if x["target"] == d["target"]][0]["seconds"] for d in ok]
put("Dp", "MultSpeedLo", ratio(min(d["seconds"] / s for d, s in zip(ok, sp))),
    "time of meet in the middle / time of dp: smallest ratio", False)
put("Dp", "MultSpeedHi", ratio(max(d["seconds"] / s for d, s in zip(ok, sp))),
    "the same: largest ratio (of the runs that ended)", False)

# ================================================================== part 4: protocol
pro = rows("protocol.jsonl")
if pro is None:
    LINES.append("% no results/protocol.jsonl: run benchmarks/dynamic_programming/run.py --part 4")
else:
    meta = [d for d in pro if d["key"] == "meta"][0]
    pts = [d for d in pro if d["key"] != "meta" and d["ratio"] is not None]
    for d in pts:
        # first call / time of the protocol, for each case (same seed), then the median
        firsts = [statistics.median(r["first"] for r in reps) for reps in d["cold"]]
        d["cold_ratio"] = statistics.median(f / r["t"] for f, r in zip(firsts, d["runs"]))
        # the same p-values as the stored run
        for r, q in zip(d["runs"], d["p_stored"]):
            assert abs(r["p"] - q) <= 1e-9 * max(q, 1e-300), d["key"]
    LINES.append(f"% protocol: package {meta['version']}, {meta['date']}, {meta['uptime']}")
    inrange = [d for d in pts if 1e-3 <= d["t_stored"] <= 5]
    put("Pc", "Points", integer(len(inrange)),
        "points of the benchmark timed again (gof, 2 x k, r x c; stored times 1 ms to 5 s)", False)
    r = [d["ratio"] for d in inrange]
    put("Pc", "RatioLo", f"{min(r):.2f}", "time with one run at a time / stored time: smallest", False)
    put("Pc", "RatioHi", f"{max(r):.2f}", "the same: largest", False)
    put("Pc", "RatioMed", f"{statistics.median(r):.2f}", "the same: median", False)
    loads = []
    for d in pts:
        for key in ("uptime_a", "uptime_b"):
            loads.append(float(d[key].split("load averages:")[1].split()[0]))
    put("Pc", "LoadLo", f"{min(loads):.1f}", "1-minute load average before the runs: smallest", False)
    put("Pc", "LoadHi", f"{max(loads):.1f}", "the same: largest", False)
    for who, name, label in (("ours", "Ours", "our tools"), ("existing", "Existing", "existing tools")):
        c = [d["cold_ratio"] for d in inrange if d["tool"] == who]
        put("Pc", f"Cold{name}Lo", ratio(min(c)),
            f"first call in a new process / time of the protocol, {label}: smallest", False)
        put("Pc", f"Cold{name}Hi", ratio(max(c)), "the same: largest", False)
        put("Pc", f"Cold{name}Med", ratio(statistics.median(c)), "the same: median", False)
    ms = [1e3 * (d["t_first"] - d["t_now"]) for d in inrange if d["tool"] == "existing"]
    put("Pc", "ColdExistingExtraMsHi", sig(max(ms)),
        "existing tools: first call minus the time of the protocol, largest (ms)", False)
    g3 = [d for d in pts if d["family"] == "gof" and d["shape"] == 3 and d["tool"] == "ours"]
    if g3:
        d = g3[0]
        put("Pc", "GofThreeN", integer(d["n"]), "multinomial test, k = 3: n of the point", False)
        put("Pc", "GofThreeFirstMs", sig(1e3 * d["t_first"]), "the same: first call in a new process (ms)", False)
        put("Pc", "GofThreeProtMs", sig(1e3 * d["t_now"]), "the same: time of the protocol (ms)", False)
        put("Pc", "GofThreeColdRatio", ratio(d["cold_ratio"]), "the same: first call / time of the protocol", False)

OUT.write_text("\n".join(LINES) + "\n")
print("\n".join(LINES))
