"""Relative error of our multinomial test against full enumeration in exact arithmetic.

k = 2 to 8; statistics chisq, llr and prob; for each k, three null laws with
probabilities a_i / 2^m (exact in floating point):
  fixed:  proportional to 1 + c/k (m = 10);
  random: random a_i >= 1 (m = 10);
  skewed: a_0 = 1 and random other a_i, with m large enough that pi_0^n is
          below 1e-300.
Observations: x(s) = round((1 - s) n pi + s n e_0) for s on a grid of [0, 1]
(from the expected counts to "all counts in category 0"); for each target
p (0.5 down to 1e-300) the x whose p-value (our tool) is nearest to the
target on the log scale; and two draws under the null. The exact p-value
comes from build/enum_exact. If a case has a near tie (an outcome less
extreme than x, but inside the margin NEAR_SWEEP max(|T|, 1), 10 times the
tie tolerance tau = 1e-8 max(|T|, 1) of our tool), the tie rule decides the
p-value: the reference is then the exact p-value with the rule of the tool
(T(y) >= T(x) - tau, decided exactly), and the case is checked to have no
outcome with T(x) - T(y) between 0.99 tau and 1.01 tau.

Writes results/sweep.json. usage: python3 sweep.py [--jobs 4]   (about 3 min)
"""
import argparse
import json
import math
import os
import random
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np

import exactcounts as ec

from common import RESULTS, mult_spec, rel_err, run_enum

# n for each k: 1e3 to 3e6 outcomes
SIZES = {2: 1000, 3: 1000, 4: 200, 5: 70, 6: 40, 7: 30, 8: 24}
STATS = ["chisq", "llr", "prob"]
NEAR_SWEEP = 1e-7  # only our tool here: 10 times its tie tolerance
TARGETS = [0.5, 0.1, 1e-2, 1e-4, 1e-8, 1e-15, 1e-30, 1e-60, 1e-100, 1e-150, 1e-200, 1e-250, 1e-300]


def null_laws(k, n):
    rng = random.Random(1000 + k)
    w = [1 + c / k for c in range(k)]
    a = [max(1, round(1024 * v / sum(w))) for v in w]
    a[-1] += 1024 - sum(a)
    laws = {"fixed": (a, 10)}
    cuts = sorted(rng.sample(range(1, 1024), k - 1))
    laws["random"] = ([b - c for b, c in zip(cuts + [1024], [0] + cuts)], 10)
    m = max(math.ceil(300 / (n * math.log10(2))) + 1, math.ceil(math.log2(k)) + 1)
    cuts = sorted(rng.sample(range(1, 2 ** m - 1), k - 2))
    laws["skewed"] = ([1] + [b - c for b, c in zip(cuts + [2 ** m - 1], [0] + cuts)], m)
    for a, m in laws.values():
        assert sum(a) == 2 ** m and min(a) >= 1, (a, m)
    return laws


def ladder(n, pi):
    out = []
    e0 = np.zeros(len(pi))
    e0[0] = n
    for s in np.linspace(0, 1, 401):
        v = (1 - s) * n * np.array(pi) + s * e0
        x = [int(round(u)) for u in v]
        j = int(np.argmax(x))
        x[j] += n - sum(x)
        if min(x) >= 0 and x not in out:
            out.append(x)
    return out


def make_cases():
    cases = []
    for k, n in SIZES.items():
        for law, (a, m) in null_laws(k, n).items():
            pi = [v / 2 ** m for v in a]
            xs = ladder(n, pi)
            rng = np.random.default_rng([k, m, 7])
            draws = [rng.multinomial(n, pi).tolist() for _ in range(2)]
            for stat in STATS:
                ps = [(x, ec.multinomial_test(x, pi, stat).pvalue) for x in xs]
                ps = [(x, p) for x, p in ps if p > 1e-305]
                chosen = [d for d in draws]
                for t in TARGETS:
                    x, p = min(ps, key=lambda c: abs(math.log10(c[1]) - math.log10(t)))
                    if x not in chosen:
                        chosen.append(x)
                for x in chosen:
                    cases.append(dict(k=k, n=n, law=law, a=a, m=m, pi=pi, stat=stat, x=x))
    return cases


def ours(c):
    t0 = time.perf_counter()
    r = ec.multinomial_test(c["x"], c["pi"], c["stat"])
    c["p_ours"], c["method"], c["seconds_ours"] = r.pvalue, r.method, time.perf_counter() - t0
    c["T"] = ec.multinomial_statistic(c["x"], c["pi"], c["stat"])


def run_case(c):
    margin = NEAR_SWEEP * max(abs(c["T"]), 1.0)
    ref = run_enum(mult_spec(c["a"], c["x"], c["stat"], margin))
    c["p_exact"], c["near"], c["ties"], c["gap"], c["outcomes"] = ref["p"], ref["near"], ref["ties"], ref["gap"], ref["count"]
    c["err_exact_ties"] = rel_err(c["p_ours"], ref["p"])
    c["p_ref"] = ref["p"]
    if ref["near"] > 0:  # the tie rule of the tool: margin tau
        tau = 1e-8 * max(abs(c["T"]), 1.0)
        r = {f: run_enum(mult_spec(c["a"], c["x"], c["stat"], f * tau)) for f in (0.99, 1.0, 1.01)}
        c["tie_rule_clear"] = r[0.99]["near"] == r[1.01]["near"]
        c["near_tau"] = r[1.0]["near"]
        c["p_ref"] = r[1.0]["p_margin"]
    c["err"] = rel_err(c["p_ours"], c["p_ref"])
    return c


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=4)
    args = ap.parse_args()
    t0 = time.time()
    cases = make_cases()
    for c in cases:  # our tool, in this process, one call at a time
        ours(c)
    print(f"{len(cases)} cases chosen in {time.time() - t0:.0f} s", flush=True)
    with ThreadPoolExecutor(args.jobs) as ex:
        out = list(ex.map(run_case, cases))
    ok = [c for c in out if c["near"] == 0 or c["tie_rule_clear"]]
    worst = max(ok, key=lambda c: c["err"])
    summary = dict(
        cases=len(out), counted=len(ok), near_tie_cases=sum(c["near"] > 0 for c in out),
        near_tie_cases_inside_tau=sum(c.get("near_tau", 0) > 0 for c in out),
        max_rel_err_near_tie_cases=max((c["err"] for c in ok if c["near"] > 0), default=None),
        max_rel_err_no_near_tie=max(c["err"] for c in ok if c["near"] == 0),
        max_rel_err=worst["err"], worst=worst,
        min_p=min(float(c["p_ref"]) for c in ok),
        max_rel_err_by_stat={s: max(c["err"] for c in ok if c["stat"] == s) for s in STATS},
        max_rel_err_by_k={k: max(c["err"] for c in ok if c["k"] == k) for k in SIZES},
        max_rel_err_p_below_1e100=max(c["err"] for c in ok if float(c["p_ref"]) < 1e-100),
        cases_p_below_1e200=sum(float(c["p_ref"]) < 1e-200 for c in ok),
        methods=sorted({c["method"] for c in ok}),
        largest_outcomes=max(c["outcomes"] for c in ok),
        seconds=time.time() - t0, uptime=os.popen("uptime").read().strip())
    print(json.dumps({k: v for k, v in summary.items() if k != "worst"}, indent=1))
    with open(os.path.join(RESULTS, "sweep.json"), "w") as f:
        json.dump(dict(summary=summary, cases=out), f, indent=1)


if __name__ == "__main__":
    main()
