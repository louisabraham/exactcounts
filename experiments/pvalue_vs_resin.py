"""Compare the rows method (and the branch and bound of Bejerano et al.) with
the shell enumeration of Resin (2023), at fixed n.

Resin's algorithm is the R package ExactMultinom. To count the states it
evaluates and to stop on one statistic at a time, this script patches a copy
of its C++ source (downloaded separately; it is not part of this repository).

Usage:
    Rscript -e 'install.packages("ExactMultinom", lib="RLIB")'
    Rscript -e 'download.packages("ExactMultinom", ".", type="source")'
    python experiments/pvalue_vs_resin.py --rlib RLIB \
        --em-src ExactMultinom/src/multinom_test.cpp \
        --out experiments/results/pvalue_vs_resin.csv
"""

import argparse
import csv
import re
import statistics
import subprocess
import tempfile
import time
from pathlib import Path

import numpy as np

from multinomial import _core  # the package of this repository

STATS = ["prob", "chisq", "llr"]  # ExactMultinom "which" = 1, 2, 3

R_DRIVER = r"""
args <- commandArgs(TRUE)
.libPaths(c(args[1], .libPaths()))
Rcpp::sourceCpp(args[2])
cases <- read.csv(args[3], stringsAsFactors = FALSE)
target <- as.numeric(args[5]); theta <- as.numeric(args[6])
out <- list()
for (r in seq_len(nrow(cases))) {
  p <- as.numeric(strsplit(cases$p[r], ";")[[1]])
  x <- as.integer(strsplit(cases$x[r], ";")[[1]])
  o <- order(p, decreasing = TRUE); p <- p[o]; x <- x[o]
  for (w in 0:3) {
    t0 <- Sys.time(); res <- multinom_test_count(x, p, theta, w)
    t1 <- as.numeric(Sys.time() - t0, units = "secs")
    reps <- max(1, min(2000, ceiling(target / max(t1, 1e-7))))
    t0 <- Sys.time()
    for (i in seq_len(reps)) multinom_test_count(x, p, theta, w)
    el <- as.numeric(Sys.time() - t0, units = "secs") / reps
    out[[length(out) + 1]] <- data.frame(case = cases$case[r], which = w,
      p_prob = res[1], p_chisq = res[2], p_llr = res[3],
      npts = res[4], radius = res[5], sec = el)
  }
}
write.csv(do.call(rbind, out), args[4], row.names = FALSE)
"""


def patch_exactmultinom(src_path, out_path):
    """Count evaluated states and allow stopping on a single statistic."""
    src = Path(src_path).read_text()
    src = re.sub(
        r"if\(prob(_pm|_mp)? > stat_prob\)", lambda m: "npts++; " + m.group(0), src
    )
    src = src.replace("int len;", "int len;\nlong long npts;", 1)
    src = src.replace(
        "NumericVector multinom_test_cpp(IntegerVector x, NumericVector p,"
        "double theta = 0.0001){",
        "NumericVector multinom_test_count(IntegerVector x, NumericVector p,"
        "double theta, int which){\n  npts = 0;",
    )
    old = (
        "  } while ((newProbs_prob > 0 || newProbs_chisq > 0 || newProbs_llr > 0"
        " || r < 2)\n             && (sumProbs_prob <= 1-theta || sumProbs_chisq"
        " <= 1-theta || sumProbs_llr <= 1-theta)  && r < n);"
    )
    new = (
        "  } while (((which == 0 ? (newProbs_prob > 0 || newProbs_chisq > 0 ||"
        " newProbs_llr > 0) : which == 1 ? newProbs_prob > 0 : which == 2 ?"
        " newProbs_chisq > 0 : newProbs_llr > 0) || r < 2) && (which == 0 ?"
        " (sumProbs_prob <= 1-theta || sumProbs_chisq <= 1-theta ||"
        " sumProbs_llr <= 1-theta) : which == 1 ? sumProbs_prob <= 1-theta :"
        " which == 2 ? sumProbs_chisq <= 1-theta : sumProbs_llr <= 1-theta)"
        " && r < n);"
    )
    ret = "return NumericVector::create(1-sumProbs_prob,1-sumProbs_chisq,1-sumProbs_llr);"
    assert old in src and ret in src, "unexpected ExactMultinom source"
    src = src.replace(old, new).replace(
        ret,
        "return NumericVector::create(1-sumProbs_prob,1-sumProbs_chisq,"
        "1-sumProbs_llr,(double)npts,(double)r);",
    )
    Path(out_path).write_text(src)


CONFIGS = [(3, 100), (3, 1000), (3, 10000), (4, 100), (4, 1000), (4, 5000),
           (5, 50), (5, 200), (5, 1000), (6, 50), (6, 200), (7, 100), (8, 50)]


def make_cases(draws, seed):
    rng = np.random.default_rng(seed)
    cases = []
    for k, n in CONFIGS:
        for shape in ["uniform", "skewed"]:
            if shape == "uniform":
                p = np.full(k, 1.0 / k)
            else:
                p = 0.5 ** np.arange(k)
                p /= p.sum()
            for _ in range(draws):
                x = rng.multinomial(n, p)
                cases.append(dict(case=len(cases), k=k, n=n, shape=shape,
                                  p=[float(v) for v in p], x=[int(v) for v in x]))
    return cases


def time_call(fn, target):
    t0 = time.perf_counter()
    res = fn()
    t1 = time.perf_counter() - t0
    reps = max(1, min(2000, int(np.ceil(target / max(t1, 1e-7)))))
    t0 = time.perf_counter()
    for _ in range(reps):
        fn()
    return res, (time.perf_counter() - t0) / reps


METHODS = ("rows", "bb")


def run_method(row, c, stat, method, args):
    """Time one method on one case and store its columns in row.

    "bb" is the branch and bound of Bejerano et al. (2004); it has no
    probability statistic and ignores theta (it sums the tail directly).
    """
    if method == "bb" and stat == "prob":
        row.update({f"{method}_{key}": None for key in
                    ("pvalue", "below", "popped", "states", "sec")})
        return
    res, sec = time_call(
        lambda: _core.pvalue(c["p"], c["x"], stat, 0.0, method, args.theta,
                             1e-8), args.target)
    row[f"{method}_pvalue"] = res["pvalue"]
    row[f"{method}_below"] = res["below_theta"]
    row[f"{method}_popped"] = res["outcomes"]
    row[f"{method}_states"] = res["evaluations"]
    row[f"{method}_sec"] = sec


def merge(args, cases):
    """Rerun some methods and merge their columns into the existing CSV."""
    with open(args.out) as f:
        rows = list(csv.DictReader(f))
    by_case = {c["case"]: c for c in cases}
    for row in rows:
        c = by_case[int(row["case"])]
        assert int(row["k"]) == c["k"] and int(row["n"]) == c["n"]
        for method in args.merge_methods:
            run_method(row, c, row["stat"], method, args)
        # the cases are regenerated from the seed: check they are the same
        if row.get("bb_pvalue") not in (None, "") and row["rows_below"] in (False, "False"):
            assert abs(float(row["bb_pvalue"]) - float(row["rows_pvalue"])) < 1e-8, row
    fields = list(rows[0])
    with open(args.out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)
    print(f"merged {args.merge_methods} into {args.out}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rlib")
    ap.add_argument("--em-src")
    ap.add_argument("--out", default="experiments/results/pvalue_vs_resin.csv")
    ap.add_argument("--draws", type=int, default=10)
    ap.add_argument("--theta", type=float, default=1e-4)
    ap.add_argument("--target", type=float, default=0.02)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--merge-methods", nargs="+", default=None,
                    help="only run these methods and merge their columns "
                         "into the existing --out file (ExactMultinom is not rerun)")
    args = ap.parse_args()

    cases = make_cases(args.draws, args.seed)
    if args.merge_methods:
        merge(args, cases)
        return
    tmp = Path(tempfile.mkdtemp())
    patch_exactmultinom(args.em_src, tmp / "em_count.cpp")
    with open(tmp / "cases.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["case", "p", "x"])
        for c in cases:
            w.writerow([c["case"], ";".join(repr(v) for v in c["p"]),
                        ";".join(map(str, c["x"]))])
    (tmp / "driver.R").write_text(R_DRIVER)
    print(f"Running ExactMultinom on {len(cases)} cases ...", flush=True)
    subprocess.run(["Rscript", str(tmp / "driver.R"), args.rlib,
                    str(tmp / "em_count.cpp"), str(tmp / "cases.csv"),
                    str(tmp / "em.csv"), str(args.target), str(args.theta)],
                   check=True)
    em = {}
    with open(tmp / "em.csv") as f:
        for row in csv.DictReader(f):
            em[(int(row["case"]), int(row["which"]))] = row

    print("Running the rows method and the branch and bound ...", flush=True)
    rows = []
    for c in cases:
        all3 = em[(c["case"], 0)]
        for s_idx, stat in enumerate(STATS, start=1):
            one = em[(c["case"], s_idx)]
            row = dict(case=c["case"], k=c["k"], n=c["n"], shape=c["shape"],
                       stat=stat, em_pvalue=float(one["p_" + stat]),
                       em_states=int(float(one["npts"])),
                       em_radius=int(float(one["radius"])),
                       em_sec=float(one["sec"]),
                       em_all3_states=int(float(all3["npts"])),
                       em_all3_sec=float(all3["sec"]))
            for method in METHODS:
                run_method(row, c, stat, method, args)
            rows.append(row)

    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    with open(args.out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    summarize(rows, args.theta)


def summarize(rows, theta):
    exact = [r for r in rows if r["em_pvalue"] >= theta and not r["rows_below"]]
    diff = max(abs(r["em_pvalue"] - r["rows_pvalue"]) for r in exact)
    print(f"\n{len(exact)} (case, stat) pairs with p >= theta; "
          f"max |p_rows - p_ExactMultinom| = {diff:.2e}")
    print("\nMedians over draws. EM = ExactMultinom stopping on this statistic"
          " only.\nsub = size of the set {T < T_obs}.")
    hdr = (f"{'k':>2} {'n':>6} {'shape':>8} {'stat':>6} | {'EM states':>10} "
           f"{'sub':>10} {'EM/sub':>6} | {'EM ms':>8} {'rows ms':>8} {'bb ms':>8} "
           f"{'EM/rows':>7}")
    print(hdr)
    print("-" * len(hdr))
    keys = sorted({(r["k"], r["n"], r["shape"], r["stat"]) for r in rows},
                  key=lambda t: (t[0], t[1], t[2], STATS.index(t[3])))
    med = statistics.median
    for key in keys:
        g = [r for r in rows if (r["k"], r["n"], r["shape"], r["stat"]) == key]
        bb = [r["bb_sec"] for r in g if r["bb_sec"] is not None]
        bb_ms = f"{1e3 * med(bb):>8.3f}" if bb else f"{'-':>8}"
        print(f"{key[0]:>2} {key[1]:>6} {key[2]:>8} {key[3]:>6} | "
              f"{med(r['em_states'] for r in g):>10.0f} "
              f"{med(r['rows_popped'] for r in g):>10.0f} "
              f"{med(r['em_states'] / max(r['rows_popped'], 1) for r in g):>6.2f} | "
              f"{1e3 * med(r['em_sec'] for r in g):>8.3f} "
              f"{1e3 * med(r['rows_sec'] for r in g):>8.3f} {bb_ms} "
              f"{med(r['em_sec'] / r['rows_sec'] for r in g):>7.2f}")


if __name__ == "__main__":
    main()
