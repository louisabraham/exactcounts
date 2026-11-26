#!/usr/bin/env python3
"""Write every figure, table and number of paper/main.tex from the stored results (about 15 s).

Inputs: experiments/bench/results/ (frontier.jsonl, frontier_max_n_1s.json, correctness.json)
and data/published_tests/published_tests.json. Outputs: paper/figures/*.pdf, paper/generated/*.
"""
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
SCRIPTS = [
    "fig_methods.py",    # Figure 2: the three ways to sum
    "bench_figures.py",  # Section 4: Figure 3, Tables 3 and 4, numbers_bench.tex
    "review.py",         # Figure 1 and Section 5: Figures 4 and 5, numbers_review.tex
]

for s in SCRIPTS:
    r = subprocess.run([sys.executable, str(HERE / s)], capture_output=True, text=True)
    print(f"{s}: {'ok' if r.returncode == 0 else 'FAILED'}")
    if r.returncode:
        print(r.stderr[-2000:])
        sys.exit(1)
