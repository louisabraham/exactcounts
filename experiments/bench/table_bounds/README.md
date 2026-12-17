# Certified bounds of the p-value of r x c tables

This folder tests the two bounds of `core/exactcounts/rxc_bounds.hpp` on
synthetic tables (no data of the published tests):

- Young's bound: a Chernoff bound with Young's inequality (`young_bounds`).
- The Fourier method (`fourier_plan`, then `fourier_bounds`).

Each run starts from `detail_rxc::setup_net` and `detail_rxc::bounds_problem`,
as `table_rxc` does. The Fourier method starts from an empty interval, so the
two bounds are measured apart.

## Files

| File | Content |
|---|---|
| `bounds.cpp` | The C++ program. `bounds enum`: lists every table with the given totals and gives the p-value of each table sent on stdin. `bounds run`: runs the bounds of one job per line of stdin, with a time limit, and prints one JSON line. It is compiled with `-DRXCB_TRACE`: stderr goes to a pipe, and a thread stamps each update of the Fourier bounds with its time. |
| `run.py` | Makes the tables, runs the program (at most 4 processes at a time), writes `results/`. |
| `results/cover.jsonl` | Part 1: one line per case (totals, target, table, statistic). |
| `results/width.jsonl` | Part 2: one line per table and time limit, with the trace. |
| `results/decide.jsonl` | Part 3: one line per table: Young's bound alone, the runs of 1 s and 10 s, the exact p (smaller N). |
| `results/meta.json` | Load averages and duration of each part, and the number of workers. |

`paper/scripts/table_bounds_eval.py` reads the results and writes
`paper/generated/numbers_tbounds.tex` (macros `\Tb...`) and
`paper/figures/fig_tbounds.pdf`.

## How to run

```
python3 experiments/bench/table_bounds/run.py cover --workers 4
python3 experiments/bench/table_bounds/run.py width decide --workers 3
python3 paper/scripts/table_bounds_eval.py
```

`run.py` compiles `bounds.cpp` into `build/`. It skips the jobs that are
already in a `.jsonl` file: delete the file to run a part again. `--quick`
runs a small part of each experiment into `results_quick/`. The stored run
took 22 minutes (2 + 5 + 15) on an Apple M4 Max, 16 cores, with other jobs on
the machine: load average 9 to 48 (median 15). The times of parts 2 and 3 are
thus longer than on a free machine. (An earlier version of `run.py` stored only
the workers of the last call in `meta.json`; the workers of each part were
added by hand. `run.py` now stores them.)

## The tables

The totals are random (Dirichlet(4) proportions, each total at least 2, not
all equal). The observed table is e + t z, rounded: e is the table of the
expected counts R_i C_j / N, and z = x_v - e, where x_v is the table of the
north-west corner rule for a random order of the rows and of the columns (a
table with very small p). z has zero row and column sums, and e + t z >= 0
for t in [0, 1]. The rounding keeps the totals: each cell is rounded down or
up, with the smallest sum of |x - (e + t z)| (a small integer program,
`scipy.optimize.milp`). A bisection on t gives a table with p near a target.

## Part 1: coverage

Shapes 2x4, 2x6, 3x3, 3x4, 4x4; 4 sets of totals per shape; N such that
9,397 to 444,247 tables have the totals. Targets of p from 0.5 to 1e-8, for
X^2 and for the probability statistic. `bounds enum` is independent code: it
lists the tables row by row, computes X^2 = N sum x^2 / (R_i C_j) - N and the
probability statistic sum lgamma(x + 1) in double precision with compensated
sums, and uses the tie rule of the library: T >= T_obs - tau, tau = 1e-8
max(|T_obs|, 1) (X^2) or 1e-7. It also counts the tables with T within
1e-10 (|T| + 1) of the threshold (none were found), so the rounding of T
(about 1e-13, relative, here and in the library) cannot change the side of a
table. The bounds must hold for the p of the exact T at this threshold (the
library adds its own margin for the rounding of T). The p-value of the
library (`table_test`, no time limit) agrees to 7e-14 (relative).

Three bounds per case: Young's bound; the Fourier method with the options of
the library (stop at the width 2% of p_upper; no Fourier method when Young's
p_upper is below 1e-5); the Fourier method with a smaller goal (width 1e-3 of
p_upper, up to H = 4096) and for every p.

Result: 392 different cases (a table and a statistic), p from 2e-10 to
0.61. No bound is on the wrong side of p. For p >= 1e-3, the median width of
the Fourier interval is 2.0% of p (the goal); the largest is 3.6 p (a 2x4
table: the values of X^2 just below the threshold are within the resolution
P/H of the method). For p < 1e-3, Young's p_upper is 14 to 5000 times p
(median 36).

## Part 2: width against time

Tables beyond the 10-s frontier of the exact search
(`experiments/bench/results/frontier_max_n_10s.json`): 3x6 (N = 1500, 3000),
4x5 (500, 1000), 4x6 (400, 800), 5x5 (300, 600), 6x6 (150, 300, 1000), 8x8
(400). The asymptotic p (chi-square law) gives a table with p near 0.05; then
up to 3 corrections with a Fourier run of 3 s. One run per time limit (0.01
to 30 s), as `table_rxc` does it without the exact search: Young's bound in a
tenth of the time, then the lattice chosen for the time left, then the
Fourier method until the time limit (no stop at 2%).

| Shape, N | width at 1 s | 10 s | 30 s | lattice at 10 s |
|---|---|---|---|---|
| 3x6, 1500 | 1.7%, 1.3% | 0.8%, 1.0% | 0.8%, 1.0% | 2^14, 2^13 |
| 3x6, 3000 | 1.6%, 100% | 0.7%, 100% | 0.7%, 100% | 2^14 |
| 4x5, 500 | 11%, 12% | 1.8%, 2.8% | 1.2%, 1.5% | 2^17, 2^18 |
| 4x5, 1000 | 21%, 21% | 4.8%, 2.9% | 1.9%, 2.1% | 2^19, 2^18 |
| 4x6, 400 | 9.0%, 13% | 2.0%, 2.0% | 1.3%, 1.3% | 2^17 |
| 4x6, 800 | 24%, 25% | 3.1%, 3.2% | 1.5%, 1.5% | 2^18 |
| 5x5, 300 | 65%, 78% | 13%, 12% | 4.3%, 4.1% | 2^20 |
| 5x5, 600 | 100%, 87% | 39%, 34% | 33%, 13% | 2^21, 2^22 |
| 6x6, 150 | 91%, 100% | 32%, 75% | 14%, 42% | 2^21, 2^22 |
| 6x6, 300 | 100%, 100% | 100%, 86% | 61%, 70% | 2^24, 2^22 |

(X^2 first, then the probability statistic; 100% for the probability
statistic of 3x6, N = 3000: see "A weakness" below.) For 6x6 with N = 1000
and 8x8 with N = 400, the lattice is too large (it needs 2^26 and 2^32 to
2^33 points; the limit is 2^25 points, 1 GB): only Young's bound is left, and
at p near 0.05 it gives nothing.

## Part 3: decisions at alpha = 0.05

Shapes 3x6, 4x5, 4x6, 5x5, 6x6; for each shape a smaller N (400, 180, 130,
100, 55) and a larger N beyond the 10-s frontier (1500, 600, 450, 350, 160);
two statistics; 6 targets of p in [0.01, 0.2] (log-uniform) and the targets
1e-3, 1e-6, 1e-12 (asymptotic p). The band of a table is that of its p of
reference: the exact search (`table_test`, at most 30 s; smaller N only),
else the Fourier interval of the 10-s run if its width is at most 20%, else
the asymptotic p. Bands: 0.01 to 0.2; 10^-4.5 to 0.01 ("about 1e-3"); 1e-9
to 10^-4.5 ("about 1e-6"); below 1e-9 ("about 1e-12").

| Band | Tables | Young alone | 1 s | 10 s |
|---|---|---|---|---|
| 0.01 to 0.2, smaller N | 40 | 0% | 98% | 98% |
| 0.01 to 0.2, larger N | 51 | 0% | 67% | 82% |
| about 1e-3 | 30 | 67% | 93% | 100% |
| about 1e-6 | 22 | 100% | 100% | 100% |
| about 1e-12 | 19 | 100% | 100% | 100% |

163 different tables (two targets can give the same table; one table has p
above 0.2). Young's bound takes 4 ms (median), at most 0.04 s. In the band
0.01 to 0.2, 10 tables are not settled in 10 s: 5 are the 3x6 tables of the
weakness below, 5 are 6x6 tables (N = 160, and one with N = 55 and p =
0.0501). For the 48 tables with an exact p, no bound is on the wrong side of
it.

## A weakness found in the Fourier method

For the probability statistic, the Fourier method gives [0, 1] on some 3x6
tables with N = 1500 or 3000 (7 tables of part 3, 1 table of part 2): the
bound of the mass outside the period is 1. The bounds stay valid; they are
only useless. Cause, in `fourier_run` (`rxc_bounds.hpp`): `cut(+1)` finds the
period with a value of `log_mgf` that it reached with the tilt `tw` warmed
along the values of s. Then `mass(-1, ...)` refits `tw` for z = -8, and
`mass(+1, ...)` computes `log_mgf` again from this tilt. There the tilted cell
laws have a variance near 0, so the Newton steps of `fit_tilt` are 0
(`sv <= 1e-12`), and the bound is e^(25157 - 4666), not e^(4656.6 - 4666).
A tilt from the default start does not help: it gives 4683 (`fit_tilt` does not find the
tilt of the search). A fix: keep the value of `log_mgf` at the best s (or the
tilt) from `cut` and use it in `mass`.

## Other notes

- On small tables, the width of the Fourier interval cannot be much smaller
  than the mass of the tables with T near the threshold (within P/H): the
  law of T has atoms.
- With a time limit of 0.01 to 0.1 s, the 6x6 table with N = 300 took 0.07 to
  0.23 s: when no sum fits in the time, the plan takes the largest lattice
  (2^25 points), and the deadline does not stop its set-up.
- The exact search was slower than the frontier suggests at small p: 3x6
  with N = 400 took 16 to 30 s at p near 1e-3 and 1e-6.
- For the probability statistic and small N (6x6, N = 55), the asymptotic p
  was far from the exact p (up to a factor 4e10), so the bands use the p of
  reference, not the targets. Where the p of reference is the asymptotic p,
  it is moved into the certified interval of the 10-s run. Two targets (1e-12, 6x6, N = 55) were not
  reached.
