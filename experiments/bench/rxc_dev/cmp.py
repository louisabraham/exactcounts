"""Compares methods of bench_rxc on cases: python3 cmp.py 5x5 56 [methods] [stat] [extra args]"""
import subprocess, sys
from frontier_dev import case_table, parse
shape, n = sys.argv[1], int(sys.argv[2])
methods = (sys.argv[3] if len(sys.argv) > 3 else "mitm,rxc").split(",")
stat = sys.argv[4] if len(sys.argv) > 4 else "prob"
extra = sys.argv[5:]
for seed in range(3):
    t = case_table(parse(shape), n, seed)
    inp = f"{len(t)} {len(t[0])}\n" + "\n".join(" ".join(map(str, r)) for r in t) + "\n"
    out = []
    for m in methods:
        args = m.split(":")
        try:
            o = subprocess.run(["./bench_rxc", args[0], stat, "20"] + args[1:] + extra, input=inp, capture_output=True, text=True, timeout=25).stdout.split()
        except subprocess.TimeoutExpired:
            o = ["KILLED"]
        out.append(f"{m}: " + (" ".join(o[1:4]) if o and o[0] == "OK" else " ".join(o)))
    print(seed, " | ".join(out))
