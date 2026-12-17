# Small p-values: time and relative error against exact enumeration

These experiments measure three things:

1. The time and the relative error of our tool and of the existing tool at
   p near 0.05, 1e-8 and 1e-20 (`make_cases.py`, `time_cases.py`).
2. The relative error of our multinomial tests over many cases, k = 2 to 8,
   p down to 8.5e-305 (`sweep.py`).
3. Where the two tools of the stored benchmark (`../results/frontier.jsonl`)
   give different p-values, which tool is right (`frontier_check.py`,
   `exact_gof_big.py`).

The reference is always an exact p-value: a sum of integers over all the
outcomes, with no rounding.

## Files

| File | What it does |
|---|---|
| `enum_exact.cpp` | Full enumeration in exact integers (GMP). Multinomial tests (X^2, G, probability) with probabilities a_i / d; r x c tables (order by probability). Prints the exact p-value (40 digits), the near ties and two checks. |
| `rows_k3.cpp` | Exact p-value of X^2 for k = 3 and large n: it sums the less extreme outcomes (an interval of y_1 for each y_0) and takes d^n minus this sum. |
| `build.sh` | Builds the two programs into `build/` (needs GMP: `brew install gmp`). |
| `common.py` | Runs the enumerator; relative error; the margins of the near-tie check. |
| `check_enum.py` | Checks `enum_exact` against an enumeration with Python fractions (100 small cases). |
| `make_cases.py` | The 21 cases at small p and their exact p-values: `results/cases.json` (and `results/enum_cache.json`). |
| `time_cases.py` | Time and relative error of both tools: `results/timing.json`. |
| `sweep.py` | Correctness sweep of our multinomial tests: `results/sweep.json`. |
| `frontier_check.py` | The differences in `frontier.jsonl`, the small cases, and exact p-values: `results/frontier_check.json`. |
| `exact_gof_big.py` | Exact p-value of the gof case k = 3, n = 2^21, seed 2: `results/exact_gof_big.json`. |
| `../../../paper/scripts/small_p_numbers.py` | Writes `paper/generated/numbers_smallp.tex` (macros `\Sp...`) and `paper/generated/table_smallp.tex`. |

## How to run

```sh
cd experiments/bench/small_p
./build.sh
python3 check_enum.py            # a few seconds
python3 make_cases.py --jobs 4   # about 4 min (a few seconds with the cache)
python3 time_cases.py            # about 2 min, one call at a time
python3 sweep.py --jobs 4        # about 1 min
python3 frontier_check.py --jobs 4   # about 1.5 min
python3 exact_gof_big.py         # about 20 min, one process
python3 ../../../paper/scripts/small_p_numbers.py
```

Use at most 4 jobs, and run `time_cases.py` alone. The R packages come from
`experiments/_rlib` (see `../tools.py`).

## Method

**Exact p-value.** For a multinomial test with pi_i = a_i / d, Pr(X = y) =
W(y) / d^n with W(y) = n! / prod y_i! prod a_i^{y_i}, an integer. For a
table, Pr(Y = y) = W(y) / D with W(y) = prod_j C_j! / prod y_ij! and D =
N! / prod R_i!. The enumerator visits every outcome, updates W by exact
integer ratios, and adds W to the tail when T(y) >= T(x). The statistics are
compared exactly: X^2 as the integer sum y_i^2 L / a_i, G as a product of
powers, the probability as W. Two checks: the sum of W over all outcomes is
d^n (or D), and W after the ratio updates is equal to W from factorials.

**Probabilities.** In parts 1 and 2 the probabilities are a_i / 2^m, so the
floating-point values that the tools get are exact. In part 3 the cases of
the benchmark have pi_i = (k + i) / sum; the reference uses these rational
values, and the tools use their rounded values. The effect on p is near
1e-14 (relative), far below the differences of 1e-9 and more that we study.

**Near ties.** The tools count T(y) >= T(x) - tau: ours with tau = 1e-8
max(|T|, 1) (multinomial) or 1e-7 on log Pr (tables), ExactMultinom with a
relative 1e-8, fisher.test with a relative 1e-7 (2 x 2) or 3.45e-7 on
log Pr (FEXACT). The exact p-value counts T(y) >= T(x). These agree only
if no outcome is less extreme than x but inside tau. The enumerator counts
such outcomes inside a margin: 1e-6 max(|T|, 1) for the multinomial tests and
1e-6 on log Pr for the tables of part 1 (larger than every tau), and 1e-7
max(|T|, 1) in the sweep (only our tool). In part 1, a candidate with a near
tie is replaced by the next one (this happened for 2 of the 21 cases). In the
sweep, 21 cases have a near tie; for them the reference uses the tie rule of
our tool, and no outcome is between 0.99 tau and 1.01 tau.

**Timing.** The protocol of `../tools.py` (`_timed`, `R_BENCH`, `run_r`):
one process per call, a limit of 10 s, repeats until 0.2 s, the median of 3
means. One call at a time. Other jobs ran on the machine: the 1-minute load
average was 12 to 15 (16 cores) during the timing.

## Results

### 1. Time and relative error at small p (`results/timing.json`)

| Test | n | exact p | ours (ms) | existing (ms) | rel. error, ours | rel. error, existing |
|---|---|---|---|---|---|---|
| X^2, k = 3 | 8192 | 5.0e-02 | 0.032 | 0.14 | 5.6e-16 | 2.5e-10 |
| X^2, k = 3 | 8192 | 1.0e-08 | 0.065 | 0.39 | 5.5e-16 | 1.3e-03 |
| X^2, k = 3 | 8192 | 1.0e-20 | 0.096 | 0.82 | 5.5e-16 | 1.3e+09 (returns 1.3e-11) |
| X^2, k = 4 | 800 | 5.1e-02 | 0.18 | 0.37 | 4.1e-16 | 7.5e-11 |
| X^2, k = 4 | 800 | 9.8e-09 | 0.88 | 3.7 | 1.1e-15 | 4.1e-04 |
| X^2, k = 4 | 800 | 8.2e-21 | 2.4 | 4.4 | 2.4e-15 | returns -2.1e-13 |
| X^2, k = 5 | 200 | 5.2e-02 | 0.38 | 1.7 | 4.5e-16 | 1.8e-12 |
| X^2, k = 5 | 200 | 7.8e-09 | 3.7 | 25 | 6.5e-16 | 1.2e-05 |
| X^2, k = 5 | 200 | 9.9e-21 | 9.6 | 78 | 1.1e-16 | 9.7e+06 |
| X^2, k = 6 | 100 | 5.5e-02 | 0.27 | 9.7 | 6.5e-17 | 1.6e-12 |
| X^2, k = 6 | 100 | 1.0e-08 | 1.9 | 111 | 4.9e-16 | 9.2e-06 |
| X^2, k = 6 | 100 | 7.0e-20 | 3.4 | 86 | 3.1e-15 | returns -4.1e-14 |
| Fisher, 2 x 4 | 2000 | 5.0e-02 | 0.20 | 1.8 | 4.2e-13 | 2.9e-11 |
| Fisher, 2 x 4 | 2000 | 1.2e-08 | 0.94 | 7.8 | 3.5e-13 | 3.6e-11 |
| Fisher, 2 x 4 | 2000 | 1.2e-20 | 2.6 | 17 | 3.3e-13 | 3.8e-11 |
| Fisher, 3 x 3 | 600 | 5.0e-02 | 0.53 | 18 | 4.4e-14 | 2.0e-11 |
| Fisher, 3 x 3 | 600 | 9.5e-09 | 3.0 | 73 | 1.8e-14 | 2.1e-11 |
| Fisher, 3 x 3 | 600 | 9.8e-21 | 8.0 | 151 | 8.1e-15 | 2.3e-11 |
| Fisher, 3 x 4 | 160 | 5.0e-02 | 1.6 | 15 | 5.5e-14 | 2.3e-12 |
| Fisher, 3 x 4 | 160 | 9.4e-09 | 18 | 131 | 5.9e-14 | 1.5e-11 |
| Fisher, 3 x 4 | 160 | 8.0e-21 | 36 | 165 | 6.1e-14 | 3.1e-12 |

Existing tool: ExactMultinom 0.1.3 for X^2, fisher.test for tables. The
enumerations have 3e7 to 2e8 outcomes. ExactMultinom computes 1 minus the
sum of the less extreme outcomes: its absolute error is 4e-14 to 1e-11 at
every p, so its relative error grows as p becomes small, and at p near
1e-20 its result has no correct digit. fisher.test and our tool sum the tail.
From p near 0.05 to p near 1e-20, log(1/p) grows 15 times, our time grows 3
to 25 times, and the time of the existing tool grows 6 to 47 times.

### 2. Correctness sweep (`results/sweep.json`)

763 cases: k = 2 to 8; X^2, G and the probability; for each k three null
laws (close to 1 + c/k, random, and one with pi_0 = 2^-m very small);
observations from the expected counts to "all counts in category 0", chosen
for p from 0.5 to 1e-300, and two draws under the null. Full enumeration of up
to 2.6e6 outcomes. Methods: bypass (k < 5) and meet in the middle (k >= 5).

* Largest relative error: 1.3e-13 (X^2, k = 3, p = 2.5e-60). By statistic:
  X^2 1.3e-13, G 9.9e-14, probability 1.1e-13. By k: 1.2e-13 (k = 2),
  1.3e-13 (3), 8.7e-14 (4), 8.5e-14 (5), 4.2e-14 (6), 3.3e-14 (7),
  3.8e-14 (8).
* Smallest p: 8.5e-305; 82 cases have p below 1e-200.
* 21 cases have a near tie; in 10 of them an outcome is inside tau, so the
  tie rule changes p (by up to 7e-3, relative). Against the exact p-value with
  the tie rule of the tool, their largest relative error is 1.2e-14.

### 3. The differences in the stored benchmark (`results/frontier_check.json`)

Largest |p_ours - p_existing| per family (all draws where both tools give a
p-value):

| Family | cases | largest difference | where | cases above 1e-9 | smallest n above 1e-9 |
|---|---|---|---|---|---|
| gof | 210 | 2.7e-7 | k = 4, n = 2^21 | 35 | k = 3, n = 2^17 (1.0e-8) |
| t2k | 279 | 4.1e-7 | 2 x 5, N = 4096 | 44 | 2 x 12, N = 512 (3.4e-7) |
| rxc | 167 | 8.0e-8 | 3 x 4, N = 1024 | 5 | 5 x 6, N = 128 (1.4e-9) |
| ks1 | 153 | 5.4e-11 | k = 10, n = 32768 | 0 | none |
| ks2 | 168 | 4.8e-15 | k = 50, n = 131072 | 0 | none |
| ranks | 144 | 8.5e-14 | k = 5, n = 512 | 0 | none |

* **gof.** For each (k, n) with a difference above 1e-9 (11 of them), the
  three seeds give the same ratio (p_existing - p_ours) / (1 - p_ours), to 2
  digits. So all the probabilities of ExactMultinom have one common relative
  error, and 1 minus their sum makes it an absolute error of the p-value. The
  exact p-values of 7 cases with k = 3 (n = 2^17 and 2^18, seeds 0 to 2; and
  n = 2^21, seed 2, the largest difference for k = 3: 18 min with
  `exact_gof_big.py`) confirm it. Our relative error is at most 1.4e-15. The
  one of ExactMultinom is 2e-9 to 9.1e-7, and (p_exact - p_ExactMultinom) /
  (1 - p_exact) is 1.44e-8 for the three seeds at n = 2^17, 4.97e-9 at
  n = 2^18 and -3.27e-7 at n = 2^21 (the frontier gives -3.3e-7 for the
  three seeds there). At n = 2^21, 3 less extreme outcomes have an X^2 within
  2.7e-6 of the observed one, but the closest is 1.4e-6 away: 50 times the
  tie tolerance of both tools (2.7e-8), so the exact value is the same for
  both. No small case (k = 3 to 6, full
  enumeration possible: n up to 8192, 800, 200, 100) has a difference above
  1e-9 (the largest is 3.5e-11).
* **t2k.** Small cases: only the 2 x 3 tables with N = 16384 differ by more
  than 1e-9 (6e-9). Full enumeration (2e7 tables): our relative error is at
  most 7e-16; fisher.test is low by 8.9e-9 (relative) for the three seeds,
  a common factor of all its probabilities. In the stored benchmark, 8 of the
  15 (shape, N) with a difference above 1e-9 show such a common factor
  (2 x 3, 2 x 4 for large N: it grows with N). The other differences change
  from seed to seed at the same N. In these (shape, N), and in the one rxc
  group of the same kind (3 x 6, N = 256), all 15 relative differences above
  5e-8 have fisher.test larger (up to 1.3e-6). This agrees with the wider
  tolerance of FEXACT (3.45e-7 on log Pr, ours 1e-7), which counts more
  tables as ties, or with its merging of partial paths whose probabilities
  are within this tolerance. Full enumeration is not possible at these sizes
  (2 x 5, N = 4096: about 1e11 tables), so this cause is likely, not proved.
* **rxc.** No small case (3 x 3 up to N = 512, 3 x 4 up to N = 160) differs by
  more than 1e-9 (the largest is 5.6e-12). The cases above 1e-9 have 5 x 5,
  5 x 6 and 3 x 6 tables (N = 128 to 256) or 3 x 4 tables with N = 1024: too
  many tables for full enumeration.
* **ks1** (5.4e-11), **ks2** (4.8e-15), **ranks** (8.5e-14): rounding
  errors; no check against an exact value.
