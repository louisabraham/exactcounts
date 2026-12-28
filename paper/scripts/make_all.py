#!/usr/bin/env python3
"""Write every figure, table and number of paper/methods.tex and paper/review.tex from the stored results (about 1 min).

Inputs: the results/ folders of benchmarks/ (see benchmarks/README.md) and
data/published_tests/published_tests.json. Outputs: paper/figures/*.pdf, paper/generated/*.
"""
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
SCRIPTS = [
    "fig_methods.py",             # Sections 2 and 3: the figures of the methods
    "benchmark.py",               # Section 5 and Appendix C: time against n, correctness, largest n, numbers_benchmark.tex
    "review.py",                  # the review paper (review.tex): its figures and numbers_review.tex
    "unconditional.py",           # Section 4.3: table_unconditional.tex, numbers_unconditional.tex
    "implementation_choices.py",  # Sections 2.5, 3 and 4.1: the tail pass, the merge, the Mann-Whitney test, the listing
    "binning.py",                 # Section 4.2: binning with direct sums or with the FFT, and against Monte Carlo
    "operation_counts.py",        # Appendix C: operations divided by the bounds
    "dynamic_programming.py",     # Sections 3.4, 4.2 and 5.1: value lists, Watson, X^2 with equal probabilities, checks of the protocol
    "table_bounds.py",            # Section 4.2: evaluation of the certified bounds of tables, fig_tbounds.pdf
    "small_p.py",                 # Sections 4.1, 5.3 and 5.4: small p-values against exact enumeration, table_small_p.tex
    "fisher_exponents.py",        # Section 5.2: fitted exponents of the time of fisher.test for many r x c shapes
    "tables_mitm.py",             # Sections 3.1 and 3.3: bypass or meet in the middle for 2 x 4 and 2 x 5; the pruning bounds
    "join_inside.py",             # Section 3.3: the join between two columns against the join inside the middle column
]

for s in SCRIPTS:
    r = subprocess.run([sys.executable, str(HERE / s)], capture_output=True, text=True)
    print(f"{s}: {'ok' if r.returncode == 0 else 'FAILED'}")
    if r.returncode:
        print(r.stderr[-2000:])
        sys.exit(1)
