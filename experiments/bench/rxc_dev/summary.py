"""Table of the frontiers (largest n solved in 1 s and in 10 s) from results/frontier.jsonl.

usage: python3 summary.py   (writes results/frontier_table.md)
"""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
rows = {}
for line in open(os.path.join(HERE, "results", "frontier.jsonl")):
    d = json.loads(line)
    rows[(d["shape"], d["tool"])] = d["max_n"]  # the last line of a (shape, tool) wins
shapes = []
for s, _ in rows:
    if s not in shapes:
        shapes.append(s)
order = ["3x3", "3x4", "3x5", "3x6", "3x8", "3x10", "4x4", "4x5", "4x6", "5x5", "5x6", "6x6", "2xk12", "2xk16", "2xk20"]
shapes.sort(key=lambda s: order.index(s) if s in order else 99)
tools = ["ours:rxc", "ours:2xk", "fisher"]
names = {"ours:rxc": "table_rxc", "ours:2xk": "old table_2xk", "fisher": "fisher.test"}
out = ["| shape | " + " | ".join(f"{names[t]} 1 s | {names[t]} 10 s" for t in tools) + " |",
       "|---|" + "---|" * (2 * len(tools))]
for s in shapes:
    cells = []
    for t in tools:
        m = rows.get((s, t))
        cells += ["-" if m is None else str(m.get("1s")), "-" if m is None else str(m.get("10s"))]
    out.append(f"| {s.replace('2xk', '2x')} | " + " | ".join(cells) + " |")
text = "\n".join(out) + "\n"
open(os.path.join(HERE, "results", "frontier_table.md"), "w").write(text)
print(text)
