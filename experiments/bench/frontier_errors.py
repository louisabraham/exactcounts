"""Why did the search of the largest n stop for each existing tool: the time limit, or an error of the tool?

frontier.py keeps only the status of each call ("error", "timeout"). For each search of
results/frontier_max_n_10s.json that did not reach n = 2^23, this script takes the first point
above the largest n (the point where the search stopped). If a call of this point has the status
"error", it runs the call again and keeps the message of the tool:
  - fisher.test: the message at the largest workspace (2e9);
  - ExactMultinom: the message of multinom.test ("User interrupted or timed out." is its own time
    limit, so this is a time limit and not a failure).
Writes results/frontier_errors.json (read by paper/scripts/bench_figures.py). About 1 minute.

usage: python3 experiments/bench/frontier_errors.py
"""
import json
import os
import subprocess
import sys
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from tools import make_case, r_expr, run_r  # noqa: E402

RES = os.path.join(HERE, "results")


def fisher_message(table):
    m = "rbind(" + ",".join("c(" + ",".join(map(str, r)) + ")" for r in table) + ")"
    code = (f"m <- {m}\ncat(tryCatch({{fisher.test(m, workspace = 2e9); 'ok'}}, "
            "error = function(e) gsub('[[:space:]]+', ' ', conditionMessage(e))), '\\n')")
    o = subprocess.run(["Rscript", "--vanilla", "-e", code], capture_output=True, text=True, timeout=600)
    return o.stdout.strip()


def main():
    pts = defaultdict(dict)
    for line in open(os.path.join(RES, "frontier.jsonl")):
        d = json.loads(line)
        pts[(d["family"], json.dumps(d["shape"]), d["tool"])][d["n"]] = d
    out = []
    for f in json.load(open(os.path.join(RES, "frontier_max_n_10s.json"))):
        if f["capped"] or f["tool"] != "existing" or f["family"] == "barnard":
            continue
        key = (f["family"], json.dumps(f["shape"]), f["tool"])
        above = sorted(n for n in pts[key] if n > (f["max_n"] or 0))
        if not above:
            continue
        d = pts[key][above[0]]
        if "error" not in d["statuses"]:
            continue
        seed = d["statuses"].index("error")
        case = make_case(f["family"], f["shape"], d["n"], seed)
        if f["family"] in ("t2k", "rxc"):
            msg = fisher_message([case["x"], case["y"]] if f["family"] == "t2k" else case["table"])
        else:
            msg = run_r(*r_expr(f["family"], case), limit=30).get("msg", "")
        kind = "time" if "timed out" in msg else "failure"
        r = dict(family=f["family"], shape=f["shape"], n=d["n"], seed=seed, statuses=d["statuses"], kind=kind,
                 message=msg)
        print(json.dumps(r), flush=True)
        out.append(r)
    with open(os.path.join(RES, "frontier_errors.json"), "w") as fh:
        json.dump(out, fh, indent=1)


if __name__ == "__main__":
    main()
