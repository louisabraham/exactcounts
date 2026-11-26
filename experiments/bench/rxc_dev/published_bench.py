"""Times our exact table test on every table row of the published-tests dataset.

usage: python3 published_bench.py OUT.jsonl [--jobs 5] [--only id1,id2] [--slow]

Rows: data/published_tests/published_tests.json, rows with a table in
`counts` and exact_stat_used = "prob" or "chisq". Each row runs
`./bench_rxc pub <stat> 60` (the dispatch of the Python package: table_2xk
for 2 rows or 2 columns, else table_rxc), one thread, in its own process.
Timing inside the C++ harness, protocol of experiments/bench/tools.py: one
call if it takes more than 0.5 s, else repeated until 0.2 s, median of 3
means. A call is stopped after 60 s (max_seconds of table_rxc; the process is
killed after 65 s). --jobs: rows timed in parallel (one core each).
--slow: only the rows where the stored run of ours is slower than the
existing tool, or did not finish.
Output: one JSON line per row (id, shape, n, stat, status, p, p_lower, t,
t_existing, exact_p of the dataset).
"""
import argparse
import json
import os
import subprocess
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "..", "..", "..", "data", "published_tests", "published_tests.json")


def table_rows():
    rows = json.load(open(DATA))["rows"]
    out = []
    for r in rows:
        c = r.get("counts")
        if not c or not isinstance(c[0], list) or r.get("exact_stat_used") not in ("prob", "chisq"):
            continue
        out.append(r)
    return out


def is_slow(r):
    ex = r.get("existing_exact_status") or ""
    if not ex.startswith("ok"):
        return r.get("exact_status") != "ok"
    return r.get("exact_status") != "ok" or (r.get("time_ours_s") or 0) > (r.get("time_existing_exact_s") or 1e9)


def run(r):
    t = r["counts"]
    inp = f"{len(t)} {len(t[0])}\n" + "\n".join(" ".join(map(str, row)) for row in t) + "\n"
    try:
        o = subprocess.run([os.path.join(HERE, "bench_rxc"), "pub", r["exact_stat_used"], "60", "1"], input=inp,
                           capture_output=True, text=True, timeout=65).stdout.split()
    except subprocess.TimeoutExpired:
        o = ["KILLED"]
    d = dict(id=r["id"], shape=f"{len(t)}x{len(t[0])}", n=r["n"], stat=r["exact_stat_used"],
             t_existing=r.get("time_existing_exact_s"), existing_status=r.get("existing_exact_status"),
             exact_p=r.get("exact_p"), exact_status=r.get("exact_status"))
    if o and o[0] in ("OK", "BOUND"):
        d.update(status=o[0], p=float(o[1]), t=float(o[2]), work=int(o[3]))
        if o[0] == "BOUND":
            d.update(p_lower=float(o[4]), method=o[5])
    else:
        d.update(status=" ".join(o) or "EMPTY")
    return d


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("--jobs", type=int, default=5)
    ap.add_argument("--only", default="")
    ap.add_argument("--slow", action="store_true")
    a = ap.parse_args()
    rows = table_rows()
    if a.only:
        keep = set(a.only.split(","))
        rows = [r for r in rows if r["id"] in keep]
    if a.slow:
        rows = [r for r in rows if is_slow(r)]
    # long rows first, so the parallel run ends at about the same time
    rows.sort(key=lambda r: -(r.get("time_ours_s") or 60))
    with open(a.out, "w") as f, ThreadPoolExecutor(a.jobs) as ex:
        for d in ex.map(run, rows):
            f.write(json.dumps(d) + "\n")
            f.flush()


if __name__ == "__main__":
    main()
