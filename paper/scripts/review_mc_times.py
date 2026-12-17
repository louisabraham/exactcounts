#!/usr/bin/env python3
"""Time of R's Monte Carlo p-values on the published tables that the papers tested by Monte Carlo.

For each table of data/published_tests/paper_method.csv (the tables whose paper names a Monte Carlo method),
R computes the Monte Carlo p-value with the number of tables B of the paper (B_used): chisq.test(m,
simulate.p.value = TRUE, B = B) for the X^2 ordering, fisher.test(m, simulate.p.value = TRUE, B = B) for the
probability ordering. Timing protocol of the dataset: inside one R session, repeat the call until 0.2 s, median
of 5 such measurements. Writes paper/generated/mc_times.json ({id: seconds per call}).
Needs R; about one minute. Run before review.py: python3 paper/scripts/review_mc_times.py
"""
import csv
import json
import subprocess
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
DATA = REPO / "data" / "published_tests"
OUT = REPO / "paper" / "generated" / "mc_times.json"


def main():
    rows = {r["id"]: r for r in json.load(open(DATA / "published_tests.json"))["rows"]}
    pm = list(csv.DictReader(open(DATA / "paper_method.csv")))
    lines = ["bench <- function(f) { r <- 1",
             "  repeat { t0 <- proc.time()[['elapsed']]; for (i in 1:r) f(); el <- proc.time()[['elapsed']] - t0",
             "           if (el >= 0.2) break; r <- r * 2 }",
             "  m <- numeric(5)",
             "  for (j in 1:5) { t0 <- proc.time()[['elapsed']]; for (i in 1:r) f(); m[j] <- (proc.time()[['elapsed']] - t0) / r }",
             "  median(m) }", "set.seed(1)"]
    for p in pm:
        t = rows[p["id"]]["counts"]
        m = "rbind(" + ", ".join("c(" + ",".join(str(int(v)) for v in row) + ")" for row in t) + ")"
        f = "chisq.test" if p["stat"] == "chisq" else "fisher.test"
        lines.append(f'm <- {m}; cat("{p["id"]}", bench(function() suppressWarnings({f}(m, simulate.p.value = TRUE, '
                     f'B = {int(float(p["B_used"]))})$p.value)), "\\n")')
    import tempfile
    with tempfile.NamedTemporaryFile("w", suffix=".R", delete=False) as fh:
        fh.write("\n".join(lines) + "\n")
    o = subprocess.run(["Rscript", "--vanilla", fh.name], capture_output=True, text=True, timeout=3600,
                       stdin=subprocess.DEVNULL)
    if o.returncode:
        raise SystemExit("R failed: " + o.stderr[-800:])
    res = {}
    for ln in o.stdout.splitlines():
        a = ln.split()
        if len(a) == 2:
            res[a[0]] = float(a[1])
    ver = subprocess.run(["Rscript", "-e", "cat(format(getRversion()))"], capture_output=True, text=True).stdout.strip()
    json.dump({"R": ver, "seconds_per_call": res}, open(OUT, "w"), indent=1)
    print(f"{len(res)} of {len(pm)} tables timed; R {ver}; {OUT}")


if __name__ == "__main__":
    main()
