"""Largest relative difference between our p-values and fisher.test, over the
frontier points where both tools solved the same cases (results/points.jsonl)."""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
pts = {}
for line in open(os.path.join(HERE, "results", "points.jsonl")):
    d = json.loads(line)
    pts[(d["shape"], d["tool"], d["n"])] = d
worst = {}
for (shape, tool, n), d in pts.items():
    if tool != "fisher":
        continue
    o = pts.get((shape, "ours:rxc", n)) or pts.get((shape, "ours:2xk", n))
    if not o:
        continue
    for a, b in zip(d["p"], o["p"]):
        if a is None or b is None:
            continue
        rel = abs(a - b) / max(abs(a), 1e-300)
        if rel > worst.get(shape, (0, 0))[0]:
            worst[shape] = (rel, n, a, b)
for s, (rel, n, a, b) in sorted(worst.items()):
    print(f"{s:6s} max rel diff {rel:.2e} at n={n}: fisher {a:.15g} ours {b:.15g}")
