# Numbers of Section 3.4 and checks of the protocol of Section 5.1

These measurements give the numbers of Section 3.4 of `paper/methods.tex` (dynamic
programming) and two checks of the timing protocol of Section 5.1.
`paper/scripts/dynamic_programming.py` reads `results/` and writes
`paper/generated/numbers_dynamic_programming.tex` (macros `\Dp...` and `\Pc...`).

## Run

```
python3 benchmarks/dynamic_programming/run.py             # parts 1, 2, 3, then 4
python3 benchmarks/dynamic_programming/run.py --part 4    # part 4 only
python3 paper/scripts/dynamic_programming.py                     # the macros
```

- Parts 1 to 3 skip the runs that are already in `results/*.jsonl`. To run a part again,
  delete its file.
- Part 4 always runs again. It moves the old `results/protocol.jsonl` to
  `results/protocol.<date>.jsonl`. Run it again after a change of the library (for example
  the removal of the set-up of the log tables of multinomial tests with k = 3).
- Part 4 first waits until the 1-minute load average is below `--wait-load` (default 4), for
  at most `--max-wait` seconds (default 600).
- At most 4 processes run at the same time (`--jobs`), and only for the runs that are not
  timed (the search of the counts). The timed runs run one at a time.
- Time (Apple M4 Max, 1-minute load 6 to 22 from other jobs): part 1 about 30 s, part 2
  about 5 min, part 3 about 6 min (meet in the middle, with a limit of 200 s per call),
  part 4 about 5 min plus the wait.

## Files

- `s3.cpp`: a C++ program on the headers of `core/exactcounts` (built by `run.py` with
  `c++ -O2 -std=c++17 -I core`). It times the Cramér–von Mises test and the Watson test, and
  measures the exact lists.
- `run.py`: the four parts.
- `results/cvm_lists.jsonl`, `results/watson.jsonl`, `results/mult_dp.jsonl`,
  `results/protocol.jsonl`: one line per run. Each timed run has the load average when it
  starts (`load`, or `uptime_a` and `uptime_b` in part 4).
- `results/part*.log`: the output of the runs.

## Time of a call

As in `benchmarks/tools.py`: if the first call takes more than 0.5 s, its time;
else the call is repeated r times, with r doubled until the r calls take 0.2 s, and the time
is the median of 3 such means. One thread.

## Part 1: Cramér–von Mises, exact lists

Cases: multinomial counts with k = 5 and n = 200, and with k = 4 and n = 3000; 2 x k tables
with k = 2 to 5 and two row totals of 500. Uniform pi. The counts are the expected counts
plus t times a fixed pattern; t is found so that p is near 0.05 or near 0.5. Two more cases
use the null of Section 5 (pi_c proportional to 1 + c / k).

For each case:

- `seconds_default`: the time of `cvm_1sample` or `cvm_2sample` with the default grid (at
  most 2000 values in the list of a state). `default.exact` says that the lists did not
  stop: the p-value is exact.
- `max_state`: the largest list of one state (number of values of U_c). `max_step`: the
  largest number of values of one step (all its states). `total`: the number of values of
  all the steps.

The sizes come from `exact_lists` of `ordered.hpp`, called with the transition rows and the
terms of `cvm1_bounds` and `cvm2_bounds`. For each step c, one run stops at the first state
of step c + 1 (the callback `tick` adds a large number to the work counter, above
`max_work`) and gives the lists of step c in `ChainStart`. A run with no stop gives the same
p-value as the library (`direct.hi`; the paper script checks it). The lists hold only the
values below the observed statistic: a value above it is final and enters no list.

## Part 2: Watson U^2

- Exact lists, k = 6, n = 100, uniform pi, pi_c proportional to 1 + c / k, and
  pi_d proportional to log10(1 + 1 / d): the time of `watson_1sample` with its defaults (the
  lists, if a step has at most 6.25e6 points), the time of `watson1_lists` with no limit, and
  the largest number of points (A, B) of one step (the smallest `max_points` with no stop).
- Grid with 1e8 cells in all (`watson_1sample(..., cells = 1e8, method = "grid")`): uniform
  pi with k = 12 and k = 9, and Benford's law (k = 9), n = 100, 300 and 1000, p near 0.05 and
  near 0.5. The width is p_upper - p_lower. The counts are found with the middle of the bounds
  of the same grid.

## Part 3: multinomial X^2 with equal probabilities

k = 10, n = 1000, uniform pi, p near 0.5, 0.05, 1e-3 and 1e-6. Each call of
`exactcounts.multinomial_test(x, p, "chisq", method=...)` runs in a new process with a limit
of 200 s, for `method="dp"` and `method="mitm"`. The script checks that `dp` gives
`exact == True` and the same p-value as meet in the middle.

## Part 4: protocol checks

Points of `benchmarks/results/frontier.jsonl` (families gof, t2k and rxc; our tool and
the existing tool; small and large n; stored times from 1 ms to 5 s, and one more point below
1 ms: the multinomial test with k = 3 and n = 8 388 608).

- (a) The same protocol (`make_case` with the seeds 0, 1 and 2, `run_tool`, median of the 3
  cases), with one run at a time, and the ratio to the stored time. The stored times come from
  6 runs at the same time.
- (b) The first call in a new process: for our tool, a new Python process imports
  `exactcounts`, then times one call (and a second call); for R, a new `Rscript` process runs
  `library()` (ExactMultinom), then times one call with `Sys.time()`. For `fisher.test`, the
  workspace of the protocol is found first in another R process. 3 new processes per case,
  and the median per case. `cold_ratio`: for each case, this time divided by the time of (a)
  for the same case, then the median of the 3 cases.
- The paper script checks that the p-values are those of the stored run.
