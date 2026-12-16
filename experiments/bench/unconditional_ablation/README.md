# Ablation of Barnard's test: the sum and the optimizer

Our Barnard test differs from `scipy.stats.barnard_exact` in two parts:

- **the sum** for one value of theta. SciPy adds all (n1+1)(n2+1) outcomes. We add n1+1 terms.
- **the optimizer** that finds the maximum over theta. SciPy uses `shgo` with 32 points. We use a grid, and refine its 6 best local maxima.

This folder measures the four combinations (cells).

## How to run

```
python3 experiments/bench/unconditional_ablation/run.py          # about 11 minutes; parts: time (5.5), quality (2), large (3.5)
python3 paper/scripts/ablation.py                                # paper/generated/{table,numbers}_ablation.tex
```

It needs numpy, scipy, the installed `exactcounts` and a C++17 compiler (`c++`). Stored run: SciPy 1.18.1, NumPy 2.5.5, Python 3.14.8, Apple M4 Max.

| File | Content |
|---|---|
| `ours.cpp` | C interface to `core/exactcounts/unconditional.hpp` (same flags as the Release build of the package) |
| `cells.py` | the two sums, the two optimizers, the four cells |
| `run.py` | the three parts below; writes `results.jsonl`, one line per measure |

The sum of SciPy is its own private function. The call of `shgo` is copied from SciPy. Our optimizer is the C++ function of the package for our sum, and a Python port of it for the sum of SciPy.
On all the 7200 calls of the part `quality`, the cell (SciPy, SciPy) gives exactly the p-value of the public SciPy function, and the cell (ours, ours) exactly that of `exactcounts`.

## Results

`time`: median of 5 cases of the benchmark (`../tools.py`: equal samples, two-sided, pooled variance; same timing), 4 calls at the same time.
`quality`: 900 random tables (n1, n2 from 5 to 200; generator and seed of `core/tests/compare_unconditional.py`), 3 alternatives, 2 variances: 5400 calls. A maximum is *missed* when the p-value is below the true maximum by more than 1e-8.

| Sum | Optimizer | n = 256 | n = 2048 | n = 65536 | Exponent of n | Missed, of 5400 | Largest gap |
|---|---|---|---|---|---|---|---|
| SciPy | SciPy | 12 ms | 690 ms | > 10 s | 2.2 | 357 | 0.19 |
| SciPy | ours | 45 ms | 2.7 s | > 10 s | 2.1 | 0 | none |
| ours | SciPy | 2.3 ms | 4.4 ms | 74 ms | 1.0 | 357 | 0.19 |
| ours | ours | 0.51 ms | 4.3 ms | 450 ms | 1.5 | 0 | none |

The exponent is fitted on the 5 largest n of each cell, so the ranges of n differ: up to 8192, 4096, 4194304 and 524288.

Values of theta per p-value (median):

| Optimizer | n = 256 | n = 2048 | n = 65536 |
|---|---|---|---|
| SciPy | 105 | 149 | 306 |
| ours | 493 | 589 | 2233 |

`large`: 100 cases of the benchmark for each n, all with our sum. Missed maxima, of 100 (largest gap):

| Optimizer | n = 64 | 256 | 1024 | 4096 | 16384 | 65536 |
|---|---|---|---|---|---|---|
| SciPy, 32 points (its default) | 0 | 56 (0.14) | 96 (0.20) | 100 (0.20) | 99 (0.19) | 99 (0.21) |
| SciPy, 256 points | 0 | 0 | 12 (0.0087) | 81 (0.17) | 97 (0.19) | 99 (0.21) |
| SciPy, 2048 points | 0 | 0 | 0 | 0 | 49 (0.14) | 88 (0.20) |
| ours | 0 | 0 | 0 | 5 (0.0014) | 3 (0.0008) | 3 (0.0007) |
| ours, with 12 refined local maxima | 0 | 0 | 0 | 0 | 0 | 2 (0.0007) |

## What it shows

1. The speed comes from the sum. At n = 2048, one theta takes 4.5 ms with the sum of SciPy and 7.2 us with ours.
2. The optimizer gives no speed: ours uses 4 to 7 times more values of theta (for n up to 65536). With our sum it is still faster below n = 2048, because `shgo` is Python code: at n = 256, 91 % of the time of the cell (ours, SciPy) is outside the sum and the set-up (68 % at n = 2048, 7 % at n = 65536).
3. The correct maximum comes from the optimizer. With the same optimizer, the two sums miss the same maxima.
4. For small tables, the cause is the small number of points: `shgo` with 256 points misses none of the 5400. For large n, more uniform points are not enough: for 85 to 100 % of the maxima that SciPy misses in the part `large`, theta or 1 - theta is below 10/n. Our Chebyshev points are dense there.
5. Our optimizer also misses some maxima for n >= 4096 (11 of 300). With equal samples and a two-sided test, P(theta) is symmetric, so the 6 best local maxima are only 3 different ones. With 12 refined local maxima, 2 of these 11 misses remain.

Boschloo (one-sided, 1800 calls on the same 900 tables): SciPy's optimizer misses 1 maximum (gap 2.4e-5), ours none.

## Limits

- The true maximum is found with our sum on 40 000 points, then refined. For the part `quality` (n <= 400), this grid is proved to be within 0.025 % of the true maximum: as a function of phi, with theta = (1 - cos phi)/2, P is a trigonometric polynomial of degree n, and Bernstein's inequality bounds its second derivative. For the part `large` there is no useful proof for n >= 4096: the misses found are real, but there can be more.
- The sum of SciPy is NumPy code and ours is C++. The language does not explain the gap: SciPy's sum takes about 4 ns per outcome.
- The 6 calls (3 alternatives, 2 variances) on one table are not independent.
- Other programs ran on the machine during the timing (load 6 to 11 on 16 cores).
- The rejection sets of the two packages are equal in 7199 of 7200 calls. In the other one (Boschloo), one outcome differs by rounding and p = 1 in both.
