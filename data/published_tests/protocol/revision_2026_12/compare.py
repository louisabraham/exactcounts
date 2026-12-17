#!/usr/bin/env python3
"""Compare every field of every row of published_tests.json with a copy made before a recompute.

usage: python3 compare.py OLD.json NEW.json [--show FIELD] [--ids]
Prints, per field, how many rows changed, and per family / audit; rows added or removed; and, for the fields
that do not depend on the machine (everything except times, computed_at), the list of changed ids by field."""
import json
import math
import sys
from collections import Counter, defaultdict

TIMING = {"time_ours_s", "time_existing_exact_s", "speedup_existing_over_ours", "computed_at", "existing_exact_setting"}


def same(a, b):
    if isinstance(a, float) and isinstance(b, float):
        return a == b or (math.isnan(a) and math.isnan(b)) or abs(a - b) <= 1e-12 * max(abs(a), abs(b))
    return a == b


def main():
    old = {r["id"]: r for r in json.load(open(sys.argv[1]))["rows"]}
    new = {r["id"]: r for r in json.load(open(sys.argv[2]))["rows"]}
    show = sys.argv[sys.argv.index("--show") + 1] if "--show" in sys.argv else None
    print(f"rows: old {len(old)}, new {len(new)}; removed {sorted(set(old) - set(new))[:20]}; added {sorted(set(new) - set(old))[:20]}")
    by_field = defaultdict(list)
    extra_keys = Counter()
    for i in sorted(set(old) & set(new)):
        a, b = old[i], new[i]
        for c in sorted(set(a) | set(b)):
            if c == "extra":
                ea, eb = a.get(c) or {}, b.get(c) or {}
                for k in sorted(set(ea) | set(eb)):
                    if not same(ea.get(k), eb.get(k)):
                        extra_keys[k] += 1
                        by_field["extra." + k].append(i)
                continue
            if not same(a.get(c), b.get(c)):
                by_field[c].append(i)
    for c, ids in sorted(by_field.items(), key=lambda t: -len(t[1])):
        fam = Counter(new[i]["test_family"] for i in ids)
        aud = Counter(new[i]["audit"] for i in ids)
        print(f"{c:45s} {len(ids):6d}  families {dict(fam.most_common(4))}  audits {dict(aud.most_common(3))}")
    if show:
        for i in by_field.get(show, []):
            print(i, repr(old[i].get(show))[:120], "->", repr(new[i].get(show))[:120])


if __name__ == "__main__":
    main()
