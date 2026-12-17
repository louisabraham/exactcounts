#!/usr/bin/env python3
"""Write every figure, table and number of paper/methods.tex and paper/review.tex from the stored results (about 15 s).

Inputs: experiments/bench/results/ (frontier.jsonl, frontier_max_n_10s.json, correctness.json),
experiments/bench/fft_binning/results/summary.json and data/published_tests/published_tests.json. Outputs: paper/figures/*.pdf, paper/generated/*.
"""
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
SCRIPTS = [
    "fig_methods.py",    # Sections 2 and 3: the figures of the methods
    "bench_figures.py",  # Section 7: time against n, correctness, largest n in 1 s, numbers_bench.tex
    "review.py",         # Figure 1, Section 8 and the table of the bounds (Section 5), numbers_review.tex
    "ablation.py",       # Section 6: table_ablation.tex, numbers_ablation.tex
    "review4_numbers.py",  # Sections 3 and 4: measured costs of the tail pass, the merge and the rank test
    "fft_numbers.py",    # Section 3: binning with direct sums or with the FFT, and against Monte Carlo
]

for s in SCRIPTS:
    r = subprocess.run([sys.executable, str(HERE / s)], capture_output=True, text=True)
    print(f"{s}: {'ok' if r.returncode == 0 else 'FAILED'}")
    if r.returncode:
        print(r.stderr[-2000:])
        sys.exit(1)
