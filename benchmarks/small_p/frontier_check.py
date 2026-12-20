"""Where the two tools of the stored benchmark differ, which one is right.

1. Reads ../results/frontier.jsonl. For each family (gof, t2k, rxc, ks1,
   ks2, ranks) and each case where both tools give a p-value: |p_ours -
   p_existing|. Keeps the largest difference, the number of cases above
   1e-9, and the smallest n with a difference above 1e-9. For gof, t2k and
   rxc, each (shape, n) with a difference above 1e-9: the ratio
   r = (p_existing - p_ours) / (1 - p_ours) for gof (ExactMultinom computes
   1 minus a sum), r = (p_existing - p_ours) / p_ours for tables (fisher.test
   sums the tail). If the 3 seeds give r of the same sign within a factor
   1.5, the difference is a common relative error of all the probabilities
   of the existing tool (one factor for each n); else it depends on the case.
2. Small cases: the cases of the benchmark (tools.make_case, seeds 0, 1, 2)
   for sizes where full enumeration is possible (at most about 2e8 outcomes):
   gof k = 3 to 6, 2 x k tables k = 3 to 5, 3 x 3 and 3 x 4 tables. Both
   tools compute the p-values (no timing; fisher.test with the smallest
   workspace that works, as in the benchmark). For the cases with a
   difference above 1e-9 (at most 3 per family, the largest), the exact
   p-value by full enumeration (build/enum_exact).
3. gof, k = 3: the benchmark cases at n = 2^17 and 2^18 (the smallest n with
   a difference above 1e-9), exact p-values with build/rows_k3 (exact
   integers; the less extreme outcomes are intervals of y_1 for each y_0).
   For the multinomial tests, the exact p-value is the one of the rational
   probabilities (k + c) / sum, not of their floating-point values; the
   difference is far below 1e-9.

Writes results/frontier_check.json. usage: python3 frontier_check.py [--jobs 4]   (about 5 min)
"""
import argparse
import json
import math
import os
import subprocess
import time
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor

import exactcounts as ec

from common import HERE, NEAR_REL, RESULTS, mult_spec, rel_err, run_enum, table_spec
from tools import RLIB, make_case

FRONTIER = os.path.join(os.path.dirname(HERE), "results", "frontier.jsonl")
FAMS = ["gof", "t2k", "rxc", "ks1", "ks2", "ranks"]
FEXACT_TOL = 3.45254e-7  # tol of f2xact in R's fexact.c (on log Pr)
OUR_TABLE_TOL = 1e-7


def frontier_diffs():
    idx = {}
    for line in open(FRONTIER):
        d = json.loads(line)
        idx[(d["family"], json.dumps(d["shape"]), d["tool"], d["n"])] = d
    per = defaultdict(list)
    for (f, s, t, n), d in idx.items():
        if t != "ours" or f not in FAMS:
            continue
        e = idx.get((f, s, "existing", n))
        if not e:
            continue
        for seed, (a, b, sa, sb) in enumerate(zip(d["p"], e["p"], d["statuses"], e["statuses"])):
            if sa == sb == "ok" and a is not None and b is not None:
                per[f].append(dict(shape=json.loads(s), n=n, seed=seed, p_ours=a, p_existing=b, diff=abs(a - b),
                                   existing_larger=b > a))
    out = {}
    groups = defaultdict(list)
    for f in ("gof", "t2k", "rxc"):
        for c in per[f]:
            groups[(f, json.dumps(c["shape"]), c["n"])].append(c)
    common = defaultdict(list)
    for (f, s, n), v in groups.items():
        if len(v) < 3 or max(c["diff"] for c in v) <= 1e-9:
            continue
        r = [(c["p_existing"] - c["p_ours"]) / ((1 - c["p_ours"]) if f == "gof" else c["p_ours"]) for c in v]
        same = all(x > 0 for x in r) or all(x < 0 for x in r)
        spread = max(map(abs, r)) / max(min(map(abs, r)), 1e-300)
        common[f].append(dict(shape=json.loads(s), n=n, r=r, common_factor=same and spread <= 1.5))
    for f in FAMS:
        v = per[f]
        big = [c for c in v if c["diff"] > 1e-9]
        out[f] = dict(cases=len(v), largest=max(v, key=lambda c: c["diff"]), above_1e9=len(big),
                      smallest_n_above_1e9=min(big, key=lambda c: (c["n"], -c["diff"])) if big else None,
                      existing_larger_above_1e9=sum(c["existing_larger"] for c in big),
                      groups_above_1e9=common.get(f, []),
                      groups_common_factor=sum(g["common_factor"] for g in common.get(f, [])))
    return out


# ------------------------------------------------------------------ small cases
GRID = {  # family, shape: largest n
    ("gof", 3): 8192, ("gof", 4): 800, ("gof", 5): 200, ("gof", 6): 100,
    ("t2k", 3): 16384, ("t2k", 4): 2048, ("t2k", 5): 512,
    ("rxc", (3, 3)): 512, ("rxc", (3, 4)): 160,
}


def sizes(nmax):
    out = {2 ** e for e in range(4, 30) if 2 ** e <= nmax}
    out |= {int(round(16 * (nmax / 16) ** (i / 15))) for i in range(16)}
    return sorted(out)


def as_table(fam, case):
    return [case["x"], case["y"]] if fam == "t2k" else case["table"]


R_GOF = r"""
.libPaths(c("{lib}", .libPaths())); suppressMessages(library(ExactMultinom))
cases <- {cases}
for (cs in cases) cat(sprintf("%.17g\n", multinom.test(cs$x, cs$p, stat = "Chisq", method = "exact", theta = 0, timelimit = 60)$pvals_ex[2]))
"""
R_FISHER = r"""
cases <- {cases}
for (m in cases) {{
  ws <- NA
  for (w in c(2e5, 2e6, 2e7, 2e8, 2e9)) {{ ok <- tryCatch({{ fisher.test(m, workspace = w); TRUE }}, error = function(e) FALSE); if (ok) {{ ws <- w; break }} }}
  cat(sprintf("%.17g\n", if (is.na(ws)) NA else fisher.test(m, workspace = ws)$p.value))
}}
"""


def rvec(v):
    return "c(" + ",".join(repr(float(a)) if isinstance(a, float) else str(int(a)) for a in v) + ")"


def existing_pvalues(fam, cases):
    if fam == "gof":
        body = "list(" + ",".join(f"list(x = {rvec(c['x'])}, p = {rvec(c['p'])})" for c in cases) + ")"
        code = R_GOF.format(lib=RLIB, cases=body)
    else:
        body = "list(" + ",".join(
            "rbind(" + ",".join(rvec(r) for r in as_table(fam, c)) + ")" for c in cases) + ")"
        code = R_FISHER.format(cases=body)
    o = subprocess.run(["Rscript", "--vanilla", "-e", code], capture_output=True, text=True, check=True)
    vals = [float(w) for w in o.stdout.split()]
    assert len(vals) == len(cases), o.stderr[-500:]
    return vals


def small_cases():
    rows = []
    for (fam, shape), nmax in GRID.items():
        cases, keys = [], []
        for n in sizes(nmax):
            for seed in range(3):
                cases.append(make_case(fam, list(shape) if isinstance(shape, tuple) else shape, n, seed))
                keys.append((n, seed))
        ex = existing_pvalues(fam, cases)
        for (n, seed), c, pe in zip(keys, cases, ex):
            if fam == "gof":
                po = ec.multinomial_test(c["x"], c["p"], "chisq", max_seconds=None).pvalue
            else:
                po = ec.table_test(as_table(fam, c), "prob", max_seconds=None).pvalue
            rows.append(dict(family=fam, shape=list(shape) if isinstance(shape, tuple) else shape, n=n, seed=seed,
                             case=c, p_ours=po, p_existing=pe, diff=abs(po - pe) if math.isfinite(pe) else None))
        print(f"{fam} {shape}: {len(cases)} cases, largest difference "
              f"{max(r['diff'] or 0 for r in rows if r['family'] == fam and r['shape'] == rows[-1]['shape']):.2g}",
              flush=True)
    return rows


def rational_null(k):
    return [k + c for c in range(k)]


def exact_small(r):
    fam = r["family"]
    t0 = time.perf_counter()
    if fam == "gof":
        x, a = r["case"]["x"], rational_null(r["shape"])
        T = ec.multinomial_statistic(x, r["case"]["p"], "chisq")
        ref = run_enum(mult_spec(a, x, "chisq", NEAR_REL * max(T, 1.0)))
        ref_ours = ref
    else:
        t = as_table(fam, r["case"])
        ref = run_enum(table_spec(t, FEXACT_TOL))  # p_margin: ties within 3.45e-7 on log Pr
        ref_ours = run_enum(table_spec(t, OUR_TABLE_TOL))  # p_margin: ties within 1e-7
    r = dict(r, exact=ref["p"], exact_near=ref["near"], exact_gap=ref["gap"], outcomes=ref["count"],
             exact_with_fexact_tol=ref.get("p_margin"), exact_with_our_tol=ref_ours.get("p_margin"),
             err_ours=rel_err(r["p_ours"], ref["p"]), err_existing=rel_err(r["p_existing"], ref["p"]),
             seconds=time.perf_counter() - t0)
    return r


def exact_k3(fc):
    """gof k = 3 cases of the benchmark at n = 2^17 and 2^18, with rows_k3."""
    out = []
    for n in (2 ** 17, 2 ** 18):
        for seed in range(3):
            c = make_case("gof", 3, n, seed)
            T = ec.multinomial_statistic(c["x"], c["p"], "chisq")
            spec = " ".join(map(str, rational_null(3) + c["x"])) + f" {NEAR_REL * max(T, 1.0)!r}"
            t0 = time.perf_counter()
            o = subprocess.run([os.path.join(HERE, "build", "rows_k3")], input=spec, capture_output=True, text=True,
                               check=True)
            ref = dict(line.split(None, 1) for line in o.stdout.strip().split("\n"))
            fr = [d for d in fc["gof_points"] if d["shape"] == 3 and d["n"] == n and d["seed"] == seed]
            po, pe = (fr[0]["p_ours"], fr[0]["p_existing"]) if fr else (None, None)
            out.append(dict(n=n, seed=seed, x=c["x"], exact=ref["p"], near=int(ref["near"]), gap=float(ref["gap"]),
                            less_extreme=int(ref["less_extreme"]), p_ours=po, p_existing=pe,
                            err_ours=rel_err(po, ref["p"]), err_existing=rel_err(pe, ref["p"]),
                            abs_err_ours=abs(po - float(ref["p"])) if po is not None else None,
                            abs_err_existing=abs(pe - float(ref["p"])) if pe is not None else None,
                            seconds=time.perf_counter() - t0))
            print(f"gof k=3 n={n} seed={seed}: exact {float(ref['p']):.12g}, ours {po}, existing {pe}", flush=True)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=4)
    args = ap.parse_args()
    t0 = time.time()
    fd = frontier_diffs()
    # the gof points of the frontier, for part 3
    gof_points = []
    for line in open(FRONTIER):
        d = json.loads(line)
        if d["family"] == "gof" and d["shape"] == 3 and d["n"] in (2 ** 17, 2 ** 18) and d["tool"] == "ours":
            for line2 in open(FRONTIER):
                e = json.loads(line2)
                if (e["family"], e["shape"], e["n"], e["tool"]) == ("gof", 3, d["n"], "existing"):
                    for s in range(3):
                        gof_points.append(dict(shape=3, n=d["n"], seed=s, p_ours=d["p"][s], p_existing=e["p"][s]))
    for f, v in fd.items():
        print(f, v["cases"], "cases; largest difference", f"{v['largest']['diff']:.3g}", v["largest"]["shape"],
              v["largest"]["n"], "; above 1e-9:", v["above_1e9"], "; (shape, n) with a common factor:",
              v["groups_common_factor"], "of", len(v["groups_above_1e9"]), flush=True)
        for g in v["groups_above_1e9"]:
            print("   ", g["shape"], g["n"], " ".join(f"{x:.2g}" for x in g["r"]), g["common_factor"])
    rows = small_cases()
    big = defaultdict(list)
    for r in rows:
        if r["diff"] is not None and r["diff"] > 1e-9:
            big[r["family"]].append(r)
    chosen = []
    for fam, v in big.items():
        chosen += sorted(v, key=lambda r: -r["diff"])[:3]
    with ThreadPoolExecutor(args.jobs) as ex:
        exact = list(ex.map(exact_small, chosen))
    for r in exact:
        print(f"{r['family']} {r['shape']} n={r['n']} seed={r['seed']}: exact {float(r['exact']):.12g}, "
              f"ours {r['p_ours']:.12g} (rel. err. {r['err_ours']:.2g}), existing {r['p_existing']:.12g} "
              f"(rel. err. {r['err_existing']:.2g}), near ties {r['exact_near']}", flush=True)
    k3 = exact_k3(dict(gof_points=gof_points))
    summary_small = {}
    for fam in ("gof", "t2k", "rxc"):
        v = [r for r in rows if r["family"] == fam and r["diff"] is not None]
        summary_small[fam] = dict(cases=len(v), largest=max(v, key=lambda r: r["diff"]),
                                  above_1e9=sum(r["diff"] > 1e-9 for r in v))
    with open(os.path.join(RESULTS, "frontier_check.json"), "w") as f:
        json.dump(dict(frontier=fd, small=summary_small, small_rows=rows, exact_small=exact, exact_gof_k3=k3,
                       seconds=time.time() - t0, uptime=os.popen("uptime").read().strip()), f, indent=1)


if __name__ == "__main__":
    main()
