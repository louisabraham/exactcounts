"""mk.py <spec.py> : spec defines BASE (dict), PAPER (dict), ROWS (list of dicts); writes json and calls append."""
import json, sys, os, subprocess
ns = {}
exec(open(sys.argv[1]).read(), ns)
W = "/Users/louis/code/fast-multinomial/data/published_tests/protocol/revision/new_a5_b1"
rank = ns["PAPER"]["rank"]
rows = []
for j, r in enumerate(ns.get("ROWS", []), 1):
    d = dict(ns["BASE"]); d.update(r)
    d["id"] = f"random_pmc-{rank}-{j}"
    rows.append(d)
P = dict(ns["PAPER"]); P.setdefault("stratum", "A"); P["n_recorded"] = str(len(rows))
for k in ("pmcid","doi","year","journal","field"):
    P.setdefault(k, ns["BASE"].get(k, ""))
json.dump(rows, open(f"{W}/work/w1/json/r{rank}.json", "w"), indent=1)
json.dump([P], open(f"{W}/work/w1/json/p{rank}.json", "w"), indent=1)
if rows:
    subprocess.run(["python3", "-I", f"{W}/scripts/append.py", "rows", f"{W}/work/w1", f"{W}/work/w1/json/r{rank}.json"], check=True)
subprocess.run(["python3", "-I", f"{W}/scripts/append.py", "papers", f"{W}/work/w1", f"{W}/work/w1/json/p{rank}.json"], check=True)
