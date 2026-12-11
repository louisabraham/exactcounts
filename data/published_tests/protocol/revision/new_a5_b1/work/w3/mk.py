# helper: python3 -I mk.py <rank> <specfile.py>  ; spec defines BASE (dict) and R (list of dicts)
import json, sys, runpy
rank, spec = sys.argv[1], sys.argv[2]
ns = runpy.run_path(spec)
base, R = ns["BASE"], ns["R"]
out = []
for j, r in enumerate(R, 1):
    d = dict(base); d.update(r)
    d["id"] = f"random_pmc-b{rank}-{j}"
    out.append(d)
json.dump(out, open(f"json/r{rank}.json", "w"), ensure_ascii=False, indent=0)
print(len(out), "rows")
