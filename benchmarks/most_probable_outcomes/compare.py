"""Time of the listing of the most probable outcomes: ours, IsoSpec, greedy.

Usage: python compare.py      (needs IsoSpecPy and a C++17 compiler)
Writes results.json next to this file.
"""
import json
import re
import subprocess
import tempfile
import time
from pathlib import Path

import IsoSpecPy

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
CASES = [  # name of the macros, weights of the categories, n, eps
    ("Five", [1, 2, 3, 4, 5], 300, 1e-6),
    ("FiveSmall", [1, 2, 3, 4, 5], 300, 1e-10),
    ("Three", [1, 2, 3], 1000, 1e-6),
]
REPEATS = 5


def isospec(p, n, eps):
    """Number of outcomes and best time; the outcomes and probabilities are stored."""
    best = None
    for _ in range(REPEATS):
        t = time.perf_counter()
        s = IsoSpecPy.IsoTotalProb(
            1 - eps, atomCounts=[n], isotopeMasses=[[float(i) for i in range(1, len(p) + 1)]],
            isotopeProbabilities=[p], get_confs=True, get_minimal_pset=True)
        t = time.perf_counter() - t
        best = t if best is None else min(best, t)
    return len(s), best


def main():
    out = []
    with tempfile.TemporaryDirectory() as d:
        exe = Path(d) / "greedy_listing"
        subprocess.run(["c++", "-O3", "-std=c++17", "-pthread", "-I", str(ROOT / "core"),
                        str(ROOT / "benchmarks/most_probable_outcomes/greedy_listing.cpp"), "-o", str(exe)], check=True)
        for name, w, n, eps in CASES:
            p = [v / sum(w) for v in w]
            ours = None
            for _ in range(REPEATS if name == "Three" else 1):
                line = subprocess.run([str(exe), str(n), str(eps), *map(str, w)], check=True,
                                      capture_output=True, text=True).stdout
                g = re.search(r"ours: (\d+) outcomes [\d.]+s \((\d+) ns/outcome.*greedy: (\d+) outcomes "
                              r"[\d.]+s \((\d+) ns/outcome", line).groups()
                g = [int(v) for v in g]
                if ours is None or g[1] < ours[1]:
                    ours = g
            size, t = isospec(p, n, eps)
            out.append(dict(name=name, weights=w, n=n, eps=eps, ours_outcomes=ours[0], ours_ns=ours[1],
                            greedy_outcomes=ours[2], greedy_ns=ours[3], isospec_outcomes=size,
                            isospec_ns=1e9 * t / size))
            print(out[-1], flush=True)
    (HERE / "results.json").write_text(json.dumps(dict(isospec_version=IsoSpecPy.__version__, cases=out), indent=1) + "\n")


if __name__ == "__main__":
    main()
