"""Most probable outcomes: size of the set, passes, time.

Uniform p, eps = 1e-10. Writes experiments/results/high_mass.csv.
Run from the repository root: python experiments/high_mass.py
"""
import csv
import math
import statistics
import time

from multinomial import _core

GRID = {3: [100, 1000, 10000, 100000], 4: [100, 1000, 3000], 5: [100, 300], 6: [60]}
EPS = 1e-10

rows = []
for k, ns in GRID.items():
    for n in ns:
        p = [1.0 / k] * k
        secs = []
        for _ in range(3):
            t0 = time.perf_counter()
            r = _core.high_mass(p, n, EPS, 100_000_000)
            secs.append(time.perf_counter() - t0)
        size = len(r["prob"])
        rows.append(dict(k=k, n=n, size=size, total=math.comb(n + k - 1, k - 1),
                         level_passes=r["passes"] - 1, mass=r["mass"],
                         sec=statistics.median(secs)))
        rows[-1]["ns_per_outcome"] = 1e9 * rows[-1]["sec"] / size
        print(rows[-1], flush=True)
with open("experiments/results/high_mass.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)
