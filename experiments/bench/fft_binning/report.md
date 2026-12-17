# Binning with one FFT per step: implementation, measurements, answer

Date: 2026-12-17. Machine: Apple M4 Max, one thread. Nothing is committed.

## 1. Answer to the question "Is our direct binning still useful?"

Yes. Keep both methods, with the automatic choice that is now in the code.

1. For multinomial tests (Benford's law, k = 9, X², G = 2048), the direct sums are faster
   up to n = 3 × 10^5 when p is near 0.05 (16 times faster at n = 10^3, 6 times at
   n = 10^4). The FFT is 1.5 times faster at n = 10^6 (p near 0.05) and 2.2 times
   faster at n = 10^6 (p near 10^-6). All the published multinomial tests that use the
   chain have n ≤ 13 781, where the direct sums are faster.
2. For small p-values, only the direct sums give a useful interval. The rounding error
   of the FFT has a bound in norm, so it is absolute: 3 × 10^-12 to 9 × 10^-11 in the
   measurements. For p near 10^-12, the FFT interval is wider than p (for example
   [0, 9 × 10^-11] where the direct sums give a width of 8 × 10^-14).
3. For Cramér–von Mises and Anderson–Darling (k = 10), the FFT step is one-dimensional,
   so its constant is smaller: the FFT is faster from n = 5000 (1.5 times), and 3.7
   times faster at n = 5 × 10^4. For 2 × k tables, from row totals of 10^4.

To remove the direct loop, the code would need an exponential tilt (as Keich and
Nagarajan) for the small p-values, and it would still be up to 16 times slower for the
usual sizes. I recommend the automatic choice, as implemented.

## 2. What is implemented, and where

| File | Content |
|---|---|
| `core/exactcounts/fft.hpp` (new) | `FFT1` (radix-2, bit reversal, `relerr()` = Higham 2002, Thm 24.2), moved from `rxc_bounds.hpp`. New: `stages()` (no bit reversal), a row stride, and two radix-2 stages in one pass (`stage2`, the same operations, so the same results and the same bound). |
| `core/exactcounts/rxc_bounds.hpp` | Uses `fft.hpp` (using-declarations); `FFTN` stays there (it uses `Prob`). |
| `core/exactcounts/multinomial.hpp` | `GofChain::run_fft(G, work, dl, mode, &ferr)`: the bins with one 2-D FFT per step. `chain_bounds(..., fft = -1)`: automatic choice. `ChainResult` has `fft` and `fft_err`. |
| `core/exactcounts/ordered.hpp` | `binom_between`; `FftLaw`, `grid_bounds_fft`: the grid of CvM/AD with one 1-D FFT per bin and step; `sum_bounds(..., law, fft = -1)`; `cvm1_bounds` and `cvm2_bounds` give the product form of their law. `SumBounds` has `fft` and `fft_err`. |
| `core/tests/test_gof_chain.cpp`, `core/tests/test_ordered.cpp` | New checks (Section 5). |
| `experiments/bench/fft_binning/` (new) | `bench.cpp`, `run.py`, `results/` (runs, Monte Carlo, summary), this report. |
| `paper/scripts/fft_numbers.py` (new) | `paper/generated/numbers_fft.tex` (macros `\Fb...`), called by `make_all.py`, read by `preamble.tex`. |

### 2.1 The product form

- Multinomial counts: with Y_c ~ Pois(n π_c) independent,
  P(X = x) = Π_c P(Y_c = x_c) / P(Pois(n) = n).
- First row of a 2 × k table: with Y_c ~ Bin(c_c, n_1/N),
  P(X = x) = Π_c P(Y_c = x_c) / P(Bin(N, n_1/N) = n_1).

The state A_c(s, g) = P(Y_1 + … + Y_c = s, rounded partial sum g) has no conditioning. A
state has the probability A_c(s, g) w_c(s) for the null law, with
w_c(s) = P(rest = n − s) / P(total = n). The weights P(Y_c = x) are near 1/sqrt(m_c) at
the mode, so the arrays keep their digits where the mass is (the prototype found that
π^x/x! loses every digit).

### 2.2 Multinomial tests (`run_fft`)

- One step: A_c(j, g) = Σ_x A_{c−1}(j − x, g − q_c(x)) P(Y_c = x). The kernel has one
  cell per x.
- Kept from `run`: the exact lists first (`chain_bounds`), the "surely in the tail" test
  with L_c after each step, the band of S_c (z = 12) with its cut mass in p_upper only,
  the last cell not rounded, the larger grids, the deadline and the memory limits.
- The parts of each state that leave the window are binomial probabilities of
  X_c | S_{c−1} = s ~ Bin(n − s, r_c): the x with q_c(x) ≥ G (outside an interval
  [xl, xr] around the mode, by convexity) and the destinations of the band where
  L_c alone is above the threshold go to the tail (p_lower); the destinations out of the
  band go to the cut mass.
- FFT: cyclic in both directions. In g, N_g = 2^m ≥ (largest g) + (largest q) + 1: no
  wrap. In s, overlap-save strips of N_s − X + 1 destinations; two strips share one
  complex FFT (real and imaginary parts), because the kernel is real. The kernel
  spectrum is computed row by row (Hermitian symmetry: only the rows ξ ≤ N_s/2). Memory:
  at most 2^25 complex cells (512 MB); else smaller strips; else `ChainStop`.
- For each step, the FFT or the dense direct sums, whichever needs fewer operations
  (first step: direct).
- Rounding error (certified): for each strip pair, with a the input, kappa the sums of
  the kernel for each g,
  ||z' − z||_2 ≤ ||a||_2 K_inf (2e + √2 γ_2 + …) + ||kappa||_2 e' min(√N_g ||a||_2, ||a||_1),
  with e the error of the two passes (Higham), e' that of the kernel rows. Then
  η = ||z' − z||_2 × sqrt(Σ_used w_c(j)^2). A negative value is set to 0 (this does not
  increase the error). The error of later steps does not grow, because
  Σ_x P(Y_c = x) w_c(s + x) = w_{c−1}(s): the weighted error of a state is shared by its
  successors and its tail and cut parts, with total weight w_{c−1}(s). So
  |p_lower' − p_lower| and |p_upper' − p_upper| are at most Σ η; the code subtracts it
  from p_lower (clip at 0) and adds it to p_upper. The usual relative 1e−10 margin stays.

### 2.3 CvM and AD (`grid_bounds_fft`)

- The term depends on S_c only, so a step is a convolution in s for each bin g, then a
  shift of row j by q_c(j). Two bins share one complex column. One FFT of the kernel per
  step.
- Rows j with q_c(j) ≥ G are outside an interval (convex term); each state goes there
  with a binomial or hypergeometric tail (`binom_outside`, `hyper_outside`): tail.
- Starts from the states of the exact lists (`ChainStart`), as `grid_bounds`.
- The same error bound (one dimension), times √2 (real and imaginary parts).

### 2.4 The automatic choice (deterministic)

The choice uses counts of operations, converted to multiply-adds of the direct sums with
constants measured on this machine (`kButterflyCost` = 3.8 and `kDenseCost` = 0.8 in
`GofChain`; `kFftButterfly` = 3.5 and `kFftDense` = 0.8 in `ordered.hpp`). So the result
does not depend on the load of the computer.

- Multinomial (`chain_bounds`, grid = 0): lists; G = 256 with direct sums; then one run
  of `run_fft` with G = 256 (its bounds are intersected with the others). The larger
  grids use the FFT if its work was smaller and if 2 × err ≤ 0.05 × tol × p_upper
  (checked again before each grid, with err growing as sqrt(G)). The FFT grids are
  powers of 2.
- CvM/AD (`sum_bounds`): for grid ≥ 1024, both methods with grid/16 bins (only if the
  direct work is above 10^7 multiply-adds, about 2 ms); the FFT is used if its work was
  smaller and if 4 × err ≤ 0.05 × (expected width).

## 3. Measurements (`experiments/bench/fft_binning/run.py`, about 15 minutes)

Same G = 2048 for both methods, one run each; p is the target of the counts (found by
bisection with the direct sums). Full table: `results/summary.md`.

### Benford's law, k = 9, X²

| n | p ≈ 0.05: direct / FFT (s) | speed of FFT | p ≈ 1e-6: direct / FFT (s) | speed | p ≈ 1e-12: FFT width / direct width |
|---|---|---|---|---|---|
| 10^3 | 0.008 / 0.128 | 0.06 | 0.023 / 0.243 | 0.09 | 3.1e-11 / 5e-14 |
| 10^4 | 0.083 / 0.506 | 0.16 | 0.213 / 0.594 | 0.36 | 3.2e-11 / 7e-14 |
| 10^5 | 0.804 / 1.242 | 0.65 | 2.12 / 2.37 | 0.89 | 3.7e-11 / 7e-14 |
| 3 × 10^5 | 2.39 / 2.47 | 0.97 | 6.31 / 4.93 | 1.28 | 5.6e-11 / 8e-14 |
| 10^6 | 7.96 / 5.24 | 1.52 | 21.0 / 9.39 | 2.24 | 8.6e-11 / 8e-14 |

Time exponents from n = 10^4 to 10^6 (p ≈ 0.05): direct n^0.99, FFT n^0.53. The widths
of the two methods are equal for p ≈ 0.05 and 1e−6 (the FFT error, 2 × 10^-11 to
4 × 10^-11, is far below the width).

### Cramér–von Mises, k = 10, uniform p

| n | p ≈ 0.05: direct / FFT (s) | speed | p ≈ 1e-6: speed | p ≈ 1e-12: FFT width / direct width |
|---|---|---|---|---|
| 500 | 0.010 / 0.014 | 0.68 | 0.49 | 7.2e-12 / 6.4e-14 |
| 2000 | 0.040 / 0.064 | 0.63 | 0.56 | 8.1e-12 / 8e-14 |
| 5000 | 0.096 / 0.066 | 1.46 | 1.06 | 8.8e-12 / 9e-14 |
| 20000 | 0.389 / 0.154 | 2.52 | 2.19 | 9.3e-12 / 8e-14 |
| 50000 | 1.094 / 0.299 | 3.66 | 3.47 | 9.6e-12 / 8e-14 |

Exponents (n = 5000 to 5 × 10^4): direct n^1.06, FFT n^0.61. 2 × k table (k = 10, two
equal row totals n): speed 0.37 at n = 1000, 1.43 at 10^4, 1.65 at 25 000 (p ≈ 0.05).

### Crossover (from `results/summary.json`)

| Test | p ≈ 0.05 | p ≈ 1e-6 | p ≈ 1e-12 |
|---|---|---|---|
| Benford, direct faster up to / FFT faster from | 3 × 10^5 / 10^6 | 10^5 / 3 × 10^5 | 3 × 10^4 / 10^5 (FFT interval useless) |
| CvM k = 10 | 2000 / 5000 | 2000 / 5000 | 10^4 / 2 × 10^4 (FFT interval useless) |
| CvM 2 × 10 table (row total) | 2500 / 10^4 | 2500 / 10^4 | not run |

The automatic choice took the FFT for CvM from n = 5000 (p ≈ 0.05 and 1e−6) and never
for p ≈ 1e−12; for the multinomial tests up to n = 10^5 it took the direct sums.

### Binning against Monte Carlo (the paragraph of the paper)

- CvM, k = 10, n = 500, p ≈ 0.04: width 9.9 × 10^-5 in 0.047 s (G = 8192, direct);
  5 × 10^6 Monte Carlo samples (NumPy): 3.2 s.
- Benford, n = 1000, p ≈ 0.046: width 7.2 × 10^-5 in 0.16 s (chain_bounds, tol 2e−3);
  Monte Carlo 2.6 s. (The paper had 0.1 s, 2.8 s, 0.2 s, 2.3 s, typed by hand.)

### Why the gain is smaller than √n / log n

The FFT costs about 0.85 ns per butterfly here, against 0.22 ns per multiply-add of the
direct sums, and it computes full rectangles (N_s, a power of 2, up to twice the
window; N_g = 2G to avoid the wrap), where the direct sums only visit the cells that are
alive (the window of the live states is about ±√t' standard deviations, and the g range
of a state is trimmed). For multinomial tests, a step is 2 column passes (log2 N_s
stages) and 2.5 row passes (log2 N_g stages) over N_s × 2G complex values. I tried
column blocks that fit in the cache: slower (5.5 s against 4.9 s at n = 10^6), so not
kept. A faster FFT library (mixed radix, SIMD) would move the crossover down by a
factor 2 to 4, but its error bound would need another proof than Higham's Theorem 24.2.

## 4. Proof sketch of the certified rounding (for the review)

1. Higham (2002), Thm 24.2: ||fl(Fx) − Fx||_2 ≤ (t η / (1 − t η)) ||Fx||_2 for the
   radix-2 Cooley–Tukey FFT, t = log2 n, η = μ + γ_4(√2 + μ), μ = 1e−15 assumed for the
   weights. Two stages in one pass do the same operations. The 2-D FFT is two passes, each
   √(size) × unitary: (1 + e_s)(1 + e_g) − 1.
2. Convolution z = F^{-1}(F a ⊙ F k): the bound of Section 2.2 follows from the triangle
   inequality, ||F a||_∞ ≤ ||a||_1, ||F k||_∞ ≤ ||k||_1, and the error of the complex
   products (≤ √2 γ_2, also true with FMA).
3. Σ_used |E| w ≤ ||E||_2 sqrt(Σ_used w²) (Cauchy–Schwarz; for the two strips in the real
   and imaginary parts, (|Re E|, |Im E|)·(w_a, w_b) ≤ |E| sqrt(w_a² + w_b²)).
4. Propagation: let D_c = computed − exact state (both with the same index-based
   decisions). |max(C', 0) − C| ≤ |C' − C| for C ≥ 0. With ε_c = Σ |D_c(s, g)| w_c(s),
   the error of the step's tail, cut and kept parts is at most ε_{c−1} + η_c, because
   Σ_x P(Y_c = x) w_c(s + x) = w_{c−1}(s) (the Poisson sums), and the binomial parts of a
   state are probabilities that sum to at most 1. By induction, both bounds move by at
   most Σ_c η_c.

Not proved in the paper as a theorem: the paper has a paragraph with this argument.

## 5. Tests

| Program | Result |
|---|---|
| `core/tests/test_gof_chain.cpp` | 2772 checks, 0 failures (new: 300 random cases with `run_fft` forced, k = 3 to 9, p down to 1e−60: the FFT bounds contain the exact p-value, are within 2 × err of the direct sums of `run_fft`, which are inside the bounds of `run`; several strip pairs (28 pairs) give the same bounds as one; `chain_bounds` with the FFT for all runs and with the automatic choice, 24 cases against meet in the middle, p from 0.5 to 1e−9, four statistics). Largest FFT error bound 3.4 × 10^-11. |
| `core/tests/test_ordered.cpp` | 5399 checks, 0 failures (new: the FFT grid forced, against full enumeration, for CvM and AD with both weights, multinomial counts and 2 × k tables, methods `grid` and `auto` (start from the lists), grids 2 to 5000: 721 runs; 12 larger cases (k = 6 to 10, n = 400 to 2500) and one with p ≈ 3 × 10^-11: the FFT bounds equal the direct ones within 2 × err; the automatic choice overlaps). |
| `test_rxc`, `test_ranks`, `test_tails`, `test_unconditional` | 13033, 2749, 68972 checks and OK, 0 failures (rxc uses the moved FFT). |
| Python (`pytest python/tests`) | 302 passed (one new test: CvM, n = 20 000, grid 2048 with the FFT against grid 256). |
| R (`testthat`) | 813 passed, 0 failures (one new test, the same case). |

## 6. Packages

- `tools/sync_core.sh` (copies the new `fft.hpp`); Python reinstalled; R: roxygen2 and
  `R CMD INSTALL` with the default library paths.
- No option changes. Help pages: the cost of `method = "dp"` (Python docstring,
  `multinomial_pvalue.Rd`) and of the grid of `cvm_test` now name the FFT and the
  automatic choice. README: no change needed (it states no cost of binning).
- `CHANGELOG.md`: one entry under 0.2.0.

## 7. Paper (`paper/methods.tex`)

- Section 3.4, CvM/AD: "Cost" now says "with direct sums"; three new paragraphs:
  "Binning with the FFT" (product form, 1-D convolution, O(kν√n log n)), "Rounding errors
  of the FFT" (norm bound, propagation, measured range 3 × 10^-12 to 9 × 10^-11, not for
  small p), "Direct sums or FFT" (crossover 2000 / 5000, 3.7 times at 5 × 10^4, 1.6 times
  for 2 × k tables, exponents 1.06 and 0.61, automatic choice).
- "Multinomial tests with many categories": the 2-D step, O(k√n ν log(nν)), Benford
  crossover (direct faster up to 3 × 10^5, 16 times at 10^3; FFT 1.5 times at 10^6, from
  3 × 10^5 at p ≈ 1e−6, 2.2 times), exponents 0.99 and 0.53, why the constant is larger,
  the automatic choice, and what is known: Baglivo et al. (Fourier transform), Keich and
  Nagarajan (FFT for G, with bounds); "We found no earlier version with the window …, for
  every separable statistic and for the ordered statistics, with a bound of the rounding
  error in the interval."
- "Binning against Monte Carlo": cost grows as n or √n log n; the four times are now
  macros from `results/summary.json` (0.05 s, 3.2 s, 0.16 s, 2.6 s).
- Table "certified bounds of this paper": multinomial row (known: "FFT, lower and upper
  bounds for G (Keich and Nagarajan)"; new: "FFT steps with a bound of the rounding
  error"); ordered row (new: "FFT steps for the first two").
- "Limits": the FFT interval includes the rounding bound; the bound is absolute.
- `paper/review.tex`: not changed (it does not state the binning cost).
- Build: `latexmk` methods, review, methods: 0 errors, 0 undefined references, the same 4
  overfull boxes as before (none new).
- All numbers come from `paper/scripts/fft_numbers.py` (macros `\Fb...`).

## 8. Published tests (`data/published_tests/`, not changed)

Rows that use the chain, and how their bounds can change when they are recomputed:

1. Multinomial tests with `method='dp'` (bounds in `extra.bounds`), 20 rows: `econ-15`,
   `econ-15-n1`, `econ-15-n2`, `econ-15-n7`, `econ-15-n9`, `econ-15-n11`, `econ-17`,
   `random_pmc-576-1`, `random_pmc-678-1`, `random_pmc-678-2`, `infeasible-14` to `-17`,
   `infeasible-22`, `ext_large-14`, `-16`, `-17`, `-18`, `-19` (k = 7 to 16,
   n = 764 to 13 781). With n ≤ 13 781 the automatic choice takes the direct sums, so the
   grids and the bounds are the same, except: (a) the extra run of the FFT with 256 bins
   uses some of the 60 s, so a run that stopped at the time limit can stop one grid
   earlier (a slightly wider interval); (b) its bounds are intersected, which can only
   make the interval smaller. Checked (read only, new Python package): `econ-15`,
   `econ-15-n1`, `infeasible-17`, `ext_large-14` and `ext_large-16` give exactly the
   stored bounds (all 15 digits).
2. CvM and AD with the grid of 2000 bins, 15 rows (`cvm_h-coronel24_*` (8),
   `cvm_h-khruachalee22_*` (4, AD), `cvm_h-lesperance16_a2`, `_w2`,
   `cvm_h-shield18_lateral`), n = 121 to 9461. Checked: all 15 give exactly the stored
   bounds. The trial with 125 bins runs only when its direct work is above 10^7
   multiply-adds, and these runs are small (0.01 s). A row with a larger n can take the
   FFT; its bounds then differ by at most twice the FFT error bound (near 10^-11).
3. Watson (6 rows): no change (no FFT for Watson).

## 9. What I did not do

- Watson (state (S, A, B)): no FFT. The step is a convolution in s for each cell (A, B),
  then a shift that depends on j in both A and B; it is possible, but the grid of Watson
  has its own layout (`watson1_bounds`).
- No exponential tilt: the FFT is not used for small p-values instead.
- No per-step mix of the sparse direct sums of `run` with the FFT in one run (the dense
  direct sums of `run_fft` are about 2.2 times slower than those of `run`).
- No mixed radix (3, 5) and no multithreading.
- A limit that was there before: when the next grid needs more than the memory limit, the
  refinement stops (for example Benford, n = 10^5, tol 1e−3: it stops at G = 4096 with a
  relative width of 1%). Fixed after this report: the next grid is now at most what fits
  in memory (n = 10^5: 0.16%; n = 3 × 10^5: 0.28%; see `CHANGELOG.md`).
- The constants of the automatic choice are measured on one machine (Apple M4 Max).
