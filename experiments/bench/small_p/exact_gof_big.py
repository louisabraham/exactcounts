"""Exact p-value of one large case of the benchmark: gof, k = 3, n = 2^21, seed 2.

There the two tools of the stored benchmark differ most for k = 3 (2.4e-7).
build/rows_k3 (exact integers) gives the exact p-value of the rational null
(3, 4, 5) / 12. Writes results/exact_gof_big.json.
usage: python3 exact_gof_big.py [--seeds 2]   (about 20 min for one seed, one process)
"""
import argparse
import json
import os
import subprocess
import time

import exactcounts as ec

from common import HERE, NEAR_REL, RESULTS, rel_err
from tools import make_case

N = 2 ** 21
FRONTIER = os.path.join(os.path.dirname(HERE), "results", "frontier.jsonl")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seeds", default="2")
    args = ap.parse_args()
    stored = {}
    for line in open(FRONTIER):
        d = json.loads(line)
        if d["family"] == "gof" and d["shape"] == 3 and d["n"] == N:
            stored[d["tool"]] = d["p"]
    out = []
    for seed in map(int, args.seeds.split(",")):
        c = make_case("gof", 3, N, seed)
        T = ec.multinomial_statistic(c["x"], c["p"], "chisq")
        spec = " ".join(map(str, [3, 4, 5] + c["x"])) + f" {NEAR_REL * max(T, 1.0)!r}"
        t0 = time.perf_counter()
        o = subprocess.run([os.path.join(HERE, "build", "rows_k3")], input=spec, capture_output=True, text=True,
                           check=True)
        ref = dict(line.split(None, 1) for line in o.stdout.strip().split("\n"))
        po, pe = stored["ours"][seed], stored["existing"][seed]
        out.append(dict(n=N, seed=seed, x=c["x"], exact=ref["p"], near=int(ref["near"]), gap=float(ref["gap"]),
                        less_extreme=int(ref["less_extreme"]), p_ours=po, p_existing=pe,
                        err_ours=rel_err(po, ref["p"]), err_existing=rel_err(pe, ref["p"]),
                        seconds=time.perf_counter() - t0, uptime=os.popen("uptime").read().strip()))
        print(json.dumps(out[-1]), flush=True)
    with open(os.path.join(RESULTS, "exact_gof_big.json"), "w") as f:
        json.dump(out, f, indent=1)


if __name__ == "__main__":
    main()
