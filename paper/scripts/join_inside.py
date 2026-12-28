#!/usr/bin/env python3
"""Numbers of the measurements of benchmarks/join_inside (Section 3.3, "A join inside the middle column").

The join between two columns (our implementation) against the join inside the middle column, on 5 x 5 and
4 x 5 tables, probability statistic, one run at a time. Reads benchmarks/join_inside/results/summary.json
(written by analyze.py there); writes generated/numbers_join_inside.tex (macros \\Ji...).

A time ratio is the time of the join inside the middle column divided by the time of the join between two
columns (above 1: the join between two columns is faster), mean over the tables of each N. Memory of the
lists: 16 bytes for each entry kept, summed over the steps.
"""
import json
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
S = json.load(open(REPO / "benchmarks" / "join_inside" / "results" / "summary.json"))
OUT = REPO / "paper" / "generated" / "numbers_join_inside.tex"
LINES = ["% written by paper/scripts/join_inside.py"]


def put(name, value, what):
    assert name.isalpha(), name
    LINES.append(f"\\newcommand{{\\Ji{name}}}{{{value}}} % {what}")


five, four, cross = S["5x5 prob 280"], S["4x5 prob 512"], S["4x5 prob 768"]
put("FiveN", five["N"], "5 x 5 tables: N near the largest N of our implementation in 10 s")
put("FiveRatio", f"{five['time_ratio']:.2f}", "5 x 5 tables at FiveN: time inside / time between")
put("FourN", four["N"], "4 x 5 tables: N near the largest N of our implementation in 10 s")
put("FourRatio", f"{four['time_ratio']:.2f}", "4 x 5 tables at FourN: time inside / time between")
put("States", f"{five['states_ratio']:.0f}", "5 x 5 tables at FiveN: states of the join stage, inside / between")
put("KeptIn", f"{five['made_per_kept_inside']:.1f}", "5 x 5 tables at FiveN: entries made for each entry kept, inside")
put("KeptBetween", f"{five['made_per_kept_between']:.0f}", "the same, between two columns")
put("MemIn", f"{16 * five['inside']['kept'] / 1e9:.1f}", "5 x 5 tables at FiveN: GB of the lists, inside (16 bytes per entry kept)")
put("MemBetween", f"{16 * five['between']['kept'] / 1e9:.1f}", "the same, between two columns")
put("CrossN", cross["N"], "4 x 5 tables: the N where the join inside the middle column was faster")
put("CrossRatio", f"{cross['time_ratio']:.2f}", "4 x 5 tables at CrossN: time inside / time between")
put("CrossSec", f"{cross['between']['t']:.0f}", "4 x 5 tables at CrossN: seconds of one p-value, between two columns")
put("CrossTables", cross["tables"], "4 x 5 tables at CrossN: number of tables")
put("Tables", five["tables"], "tables for each N of the first series")
OUT.write_text("\n".join(LINES) + "\n")
print("\n".join(LINES))
