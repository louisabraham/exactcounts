"""mk.py spec.json out.json : spec = {"common": {...}, "prefix": "random_pmc-850-", "rows": [ {...}, ... ]}; ids numbered from 1."""
import json, sys
s = json.load(open(sys.argv[1]))
out = []
for i, r in enumerate(s["rows"], 1):
    d = dict(s["common"]); d.update(r)
    d.setdefault("id", s["prefix"] + str(i))
    out.append(d)
json.dump(out, open(sys.argv[2], "w"), indent=0, ensure_ascii=False)
print(len(out), "rows")
