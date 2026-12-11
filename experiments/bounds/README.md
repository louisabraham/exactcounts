# Certified bounds for r x c tables when the exact search stops

This note gives the method, the proofs and the results of the bounds in
`core/exactcounts/rxc_bounds.hpp`. `table_rxc` (Python and R:
`table_test(..., max_seconds > 0)`) uses them when its exact search stops.

## 1. Result

Before: 30 published tests with counts had no exact p-value and no certified
decision (29 r x c tables with Pearson X^2, 1 discrete Watson U^2 test).
After (`data/published_tests/published_tests.json`, 60 s protocol of
`recompute.py`): **all 30 have a certified decision at their level 0.05**
(26 significant, 4 not significant). The table is in section 8.

- 19 tables with p_upper <= 2e-6: Chernoff upper bounds by Hoelder's
  inequality (section 3.4) for 13 of them (12 in about 1 s: the bound is
  below 1e-10, so the exact search stops after 1 s), on the lattice of
  partial sums (section 3.5) for 5, and the Fourier method for 1.
- 10 tables with p from 1e-5 to 0.8: the Fourier method (section 3.7) gives
  two-sided bounds for 9 of them, for example [0.00596, 0.00611] for a 4 x 4
  table with N = 1449 (approximate p 0.0059) and [0.109, 0.165] for a 4 x 4
  table with N = 34104 (approximate p 0.135). The tenth (N = 34104, p near
  0.002): Hoelder's bound 0.029.
- The Watson test: the existing grid with 2e8 cells instead of 1e8 (when the
  bounds of 1e8 cells contain alpha), 6.7 s: [0.0301, 0.0475].

All 29 tables are decided within the 60 s of `table_test(T, "chisq",
max_seconds=60)` with one thread (no extra time was needed). The exact
search alone (no time limit) did not finish in 25 minutes for three of them.

Two more rows (Brown's U_d^2) now have a statistic and a decision (section 9).

## 2. Setting

The table has r rows and c columns (the code transposes so that r <= c),
row totals R_i, column totals C_j, total N. Given the margins, the law of
the table x is P(x) = prod R_i! prod C_j! / (N! prod x_ij!). The statistic
is T = sum_ij g_ij(x_ij): Pearson's X^2, g_ij(x) = (x - e_ij)^2 / e_ij with
e_ij = R_i C_j / N, or the probability statistic, g_ij(x) = log x!. The
p-value is p = P(T >= lim), lim = T_obs - tau (tau: the tolerance of ties
of `table_rxc`).

Computed values. The code uses the computed cell values ĝ_ij(x) and sums
them exactly in the proofs: T̂ = sum ĝ_ij(x_ij). All cell values are >= 0,
and |T̂ - T| <= m for every table, with m = `margin` of the network,
1e-11 (|T_obs| + N log(N + 1) + 1). For X^2 the error of a cell is at most
about 2u |x - e| + 6u g (u = 2^-53), so the error of T is at most about
4u N + 6u T <= 4u N + 6u N min(r, c) (X^2 <= N (min(r, c) - 1)), far below
m; for log x! it is at most 4u T <= 4u N log N.

Notation: u = 2^-53, gam(k) = k u / (1 - k u). "Unit": one row or one
column of the table; the other direction has K lines.

## 3. The bounds and their proofs

### 3.1 Windows

Lemma 1. The marginal law of x_ij given the margins is hypergeometric:
h(x) = C(R_i, x) C(N - R_i, C_j - x) / C(N, C_j). Let [l_ij, h_ij] be the
values with log h(x) >= log h(mode) - B, and G the set of tables with all
cells in their windows. Then P(not G) <= eps_G = sum_ij (mass of h outside
[l_ij, h_ij]), and each tail mass is at most h(x0) / (1 - q), where x0 is
the first value outside and q = h(x0 + 1) / h(x0) (right tail; the same to
the left).

Proof. The union bound gives the first part. h is log-concave: h(x + 1) /
h(x) = (R - x)(C - x) / ((x + 1)(N - R - C + x + 1)) decreases with x. So
after x0 each ratio is at most q < 1 and the tail is at most a geometric
sum. In the code each log h has an absolute error at most err = (4u +
gam(9)) times the sum of the 9 log factorials (each log factorial has a
relative error <= 4u: it is a compensated sum of log k); h(x0) and q are
taken as exp(log h + err) and exp(log q + 2 err). When q > 0.999 the tail is
summed term by term. The sum over the cells gets a factor 1 + gam(2rc + 2).

The depth B is chosen from the size of the bound that is needed: eps_G is
about 1e-3 of the target (B from 8 to 60). The windows remove the tables
with a cell far in its tail. This is necessary for the Chernoff bound with
s > 0: e^{s g(x)} / x! has a second mode at the largest x when e is small,
so without the windows the moment generating function can be dominated by
tables of tiny probability.

### 3.2 The conditional moment generating function

Lemma 2. Let a_i, b_j be any real numbers, lambda_ij = e^{a_i + b_j}, z a
real or complex number, and phi_ij(x) = lambda_ij^x e^{z ĝ_ij(x)} / x! for
x in [l_ij, h_ij]. Let W(z) = sum over the tables x of G with the margins
of prod_ij phi_ij(x_ij), and W0 = e^{a.R + b.C} N! / (prod R_i! prod C_j!).
Then E[e^{z T̂} 1_G | margins] = W(z) / W0.

Proof. On a table with the margins, prod_ij lambda_ij^{x_ij} = e^{a.R +
b.C} does not depend on the table. The hypergeometric probabilities sum to
1, so sum over all tables of prod 1 / x_ij! = N! / (prod R_i! prod C_j!).
Thus P(x) = prod_ij lambda_ij^{x_ij} / x_ij! / W0, and E[e^{zT̂} 1_G] = sum
over G of P(x) prod_ij e^{z ĝ_ij(x_ij)} = W(z) / W0.

The tilts a, b do not change W(z) / W0. The code chooses them so that the
product law of the cells (independent, law proportional to phi_ij) has the
margins as means (Newton steps); this puts the mass of the convolutions
below at the margins (tighter bounds, smaller lattices).

### 3.3 Chernoff bounds

Lemma 3. For s > 0:

    p <= eps_G + e^{-s (lim - m)} W(s) / W0,
    1 - p <= eps_G + e^{s (lim + m)} W(-s) / W0.

Proof. p <= P(not G) + P(T >= lim, G). T >= lim gives T̂ >= lim - m, so
1{T >= lim} <= e^{s (T̂ - lim + m)}; take the expectation on G and use
Lemma 2. The second line is the same with 1{T < lim} <= 1{T̂ < lim + m} <=
e^{s (lim + m - T̂)}.

### 3.4 Upper bound of W(s) by Young's inequality (cheap)

Let the units be the rows (the same with the columns). For row i, U_i(y) =
prod_j phi_ij(y_j) for y in Z^c with sum y = R_i and y_j in the windows
(else 0). The tables of G with the margins are the tuples (y_1, ..., y_r)
with sum_i y_i = C, so W(s) = (U_1 * U_2 * ... * U_r)(C), a convolution on
Z^c.

Theorem 1. For p_i in [1, infinity] with sum_i 1/p_i = r - 1,

    W(s) <= prod_i ||U_i||_{p_i},   ||U_i||_p^p = (phi_i1^p * ... * phi_ic^p)(R_i).

The last convolution is on Z (1-D).

Proof. Young's inequality on the group Z^c with the counting measure
(constant 1): ||f * g||_r <= ||f||_p ||g||_q for 1/p + 1/q = 1 + 1/r. By
induction, ||f_1 * ... * f_k||_inf <= prod ||f_i||_{p_i} when sum 1/p_i =
k - 1 (the step uses Hoelder for the first factor and Young for the rest).
The norm: ||U_i||_p^p = sum over y with sum y = R_i of prod_j phi_ij(y_j)^p,
the value at R_i of the 1-D convolution of the sequences phi_ij^p.

Choice of p_i (any choice is valid). With q_i = 1 - 1/p_i, sum q_i = 1. If
the units were Gaussian with covariances proportional to their totals T_i,
the ratio bound / W would be (N prod_i T_i^{-q_i} prod_i (1 - q_i)^{1 -
q_i})^{d/2}, d = K - 1; its minimum is at q_i = 1 - kappa / T_i on the k
largest units (kappa = (k - 1) / sum 1/T_i, the largest k with all q_i > 0)
and q_i = 0 on the others. For two equal units the ratio is 1. On the
dataset the loss is a factor 1 to 30; both directions (rows and columns)
are tried and the smaller bound is kept.

Rounding. Each sequence is scaled to max 1; each partial convolution is
scaled to max 1 (its largest term is >= 1). All terms are >= 0, so a
computed sum of products has relative error <= gam(number of terms + 2),
and the exponentials add 4u per sequence; the true value is at most the
computed one times (1 + 2 rel). A product below the double range has an
absolute error <= 2 kTiny (kTiny = 2.2e-308); these errors grow at most by
the length of the next sequence, and the bound adds them. The log values
of the cells have an absolute error <= (4u + gam(6)) (|theta x| + |s g| +
log x!), summed over the cells of a unit; log W0 has an error <= (4u +
gam(2(r + c) + 4)) times the sum of the absolute values of its terms. The
returned log bound is the computed one plus all these terms.

s is chosen by a grid of 14 values and 18 golden-section steps (any s is
valid). Then the windows are made again with B from the bound found, and
the search is done again.

### 3.5 Exact W(s) on the lattice of partial sums

Let the units be the columns (or the rows: the code takes the cheaper
choice). Column j gives K_j(y) = prod_i phi_ij(y_i) on the slab {y in Z^r:
sum_i y_i = C_j}, and W(z) = (K_1 * ... * K_c)(R). Drop one coordinate k*
(the one with the largest variance): on each slab, y is a function of the
other r - 1 coordinates, so W(z) = (K~_1 * ... * K~_c)(R~) on Z^{r-1}
(the dropped coordinate of the sum is N minus the others, so it equals
R_{k*}).

Periodization. For periods M = (M_1, ..., M_{r-1}) (powers of 2), let
Per f(y mod M) = sum_w f(y + M w). Then Per K~_1 (cyclic convolution) ...
Per K~_c = Per(K~_1 * ... * K~_c), so its value at R~ mod M is

    V = W(z) + sum_{w != 0} (K~_1 * ... * K~_c)(R~ + M w).        (1)

Theorem 2. For real z = s, V >= W(s). For complex z, |V - W(z)| <=
V_0 - W_G(0), where V_0 is (1) for the moduli |phi_ij| and W_G(0) >= W0 (1 -
eps_G).

Proof. For real s every term of (1) is >= 0. For complex z, each term of
the sum in (1) is at most, in modulus, the same term with |phi_ij|; this
sum is V_0 - W_G(0). By Lemma 2 with z = 0, W_G(0) = W0 P(G) >= W0 (1 -
eps_G).

So Lemma 3 with V in place of W(s) is a certified bound for any M: a small
M only makes it larger (the code takes the periods with an estimated
aliased mass below 0.02 for the Chernoff bound).

The cyclic convolution at t = R~ mod M is (1/n) sum_theta prod_j F_j(theta)
e^{2 pi i theta.t / M}, n = prod M_d, F_j = DFT of Per K~_j. The kernels
are built by a loop over the box of the windows (the term of the dropped
coordinate comes from the total of the column).

Theorem 3 (rounding of the lattice sum). Let A_j >= ||Per K~_j(moduli)||_1,
N2_j >= its 2-norm, n2c_j >= the 2-norm of the computed kernel, g_j a bound
of the relative error of each computed kernel entry against the entry of
the moduli, e the relative 2-norm error of the d-dimensional FFT. With d_j =
g_j N2_j + e n2c_j and B_j = A_j + sqrt(n) d_j, the computed value V^ of the
sum satisfies

    |V^ - V| <= sum_j d_j prod_{k != j} B_k + (gam(4(c + D) + 8) + D mu + 4u + 8 n u^2) S,

where D = r - 1, mu = 1e-15 bounds the error of the computed roots of unity,
and S = (1/n) sum_theta |computed terms|.

Proof. FFT: Higham (Accuracy and Stability of Numerical Algorithms, 2nd ed.,
2002, Theorem 24.2): for the radix-2 Cooley-Tukey algorithm of length 2^t,
||fl(F x) - F x||_2 <= t eta / (1 - t eta) ||F x||_2, eta = mu + gam(4)
(sqrt 2 + mu). The d-dimensional FFT applies this along each axis; each
axis is sqrt(M_d) times a unitary map, so the relative errors compose as
e = prod_d (1 + e_d) - 1. With the kernel errors, ||F^_j - F_j||_2 <=
sqrt(n) d_j, and |F_j(theta)| <= A_j, |F^_j(theta)| <= B_j. A product of c
factors changes by at most sum_j |F^_j - F_j|(theta) prod_{k != j} B_k, and
(1/n) sum_theta |F^_j - F_j| <= d_j (Cauchy-Schwarz). The last term is the
rounding of the products, of the phases, and of the compensated sums. The
roots of unity come from cos and sin of an angle reduced to [0, pi/4]; mu =
1e-15 assumes an error of at most a few units in the last place for cos and
sin there (typical libraries: below one). The entries of a kernel are sums of
at most m_e terms (m_e from the widths of the windows and the periods), each
a product of K + 1 complex factors: g_j = (1 + input error)(1 + gam(3K + 6))
(1 + gam(m_e + 2)) - 1.

### 3.6 Characteristic function

For complex z = i w, Theorem 2 and Theorem 3 give chi(w) = E[e^{i w T̂} 1_G]
= W(iw) / W0 with an error bound: the rounding (Theorem 3, with A_j and N2_j
of the kernels of z = 0, which are the moduli) plus the aliased part
V_0 / W0 - (1 - eps_G) (V_0 computed, with its own error bound). The cell
factors are computed as exp(theta x - log x! - shift) e^{i w (ĝ(x) - ĝ(l))}
and the constant phase e^{i w sum ĝ(l)} is applied at the end, with its
rounding (gam(3) |angle| + 2u per factor).

### 3.7 Fourier method with the polynomials of Vaaler

Vaaler (1985, Some extremal functions in Fourier analysis, Bull. AMS 12,
Theorem 18; also Graham and Kolesnik, van der Corput's method of exponential
sums, Theorem A.6): for psi(y) = y - floor(y) - 1/2 (0 at the integers) and
H >= 1,

    |psi(y) - V_H(y)| <= F_H(y) / (2H + 2),
    V_H(y) = - sum_{h=1}^{H} rho(h / (H + 1)) sin(2 pi h y) / (pi h),
    rho(x) = pi x (1 - x) cot(pi x) + x,
    F_H(y) = sum_{|h| <= H} (1 - |h| / (H + 1)) e^{2 pi i h y}  (Fejer kernel, >= 0).

For an arc [al, be] of R/Z, I(y) = be - al + psi(al - y) - psi(be - y) is 1
inside, 0 outside and 1/2 at the ends. So

    S+(y) = be - al + V_H(al - y) - V_H(be - y) + (F_H(al - y) + F_H(be - y)) / (2H + 2) >= I(y),
    S-(y) = ... - (F_H(al - y) + F_H(be - y)) / (2H + 2) <= I(y),

trigonometric polynomials of degree H. Coefficient of e^{2 pi i m y}, m >= 1:
v_m (e^{-2 pi i m al} - e^{-2 pi i m be}) +- (1 - m/(H+1)) (e^{-2 pi i m al} +
e^{-2 pi i m be}) / (2H + 2), with v_m = -i rho(m/(H+1)) / (2 pi m); constant
term be - al +- 1/(H + 1). The test suite checks S- <= I <= S+ on a grid
for H = 1, 4, 13, 64.

Theorem 4. Let T0 be a real number, P > 0, X = (T̂ - T0) / P mod 1, and

```
al+ = (lim - m - T0) / P - delta,   al- = (lim + m - T0) / P + delta,   delta = 1e-12,
S+ : the majorant for the arc [al+, 1],   S- : the minorant for the arc [al-, 1 - delta],
wrap >= P(T̂ >= T0 + P, G) + P(T̂ < T0, G).
```

Then

```
E[S-(X) 1_G] - wrap <= p <= E[S+(X) 1_G] + wrap + eps_G,
E[S(X) 1_G] = sum_{|q| <= H} s_q chi_q,   chi_q = e^{-2 pi i q T0 / P} E[e^{2 pi i q T̂ / P} 1_G].
```

Proof. On G with T̂ in [T0, T0 + P), X = (T̂ - T0) / P is in [0, 1). If T is
at least lim, then T̂ >= lim - m, so X > al+ is inside the arc and S+(X) >= 1.
Also S+ >= I >= 0 everywhere. So 1{T >= lim} 1_G <= S+(X) 1_G + 1{T̂ not in
[T0, T0 + P)} 1_G, and p <= P(not G) + E[S+(X) 1_G] + wrap. For the lower
bound: S-(X) <= I(X) <= 1 always. If T̂ is in [T0, T0 + P) and S-(X) > 0,
then X >= al- (S- <= I, and I is 0 outside the arc), so T̂ > lim + m and T
is at least lim. Hence S-(X) 1_G <= 1{T >= lim} + 1{T̂ not in [T0, T0 + P)}
1_G. Take the expectations. Last, e^{2 pi i q X} = e^{2 pi i q (T̂ - T0) / P}
because q is an integer.

In the code: T0 is the smallest T̂ on G, or a larger value with P(T̂ < T0,
G) <= 1e-4 times the target (lower Chernoff bound, Hoelder); P is such that
P(T̂ >= T0 + P, G) <= 1e-4 times the target (upper Chernoff bound, Hoelder);
both tails are then bounded again at the chosen T0 and P. chi_0 = P(G) is in
[1 - eps_G, 1] and the code takes the end that makes the bound larger (upper)
or smaller (lower). The chi_q come from the lattice (section 3.6), q = 1 ...
H, with chi_{-q} = conj(chi_q); the error of the sum is sum_q 2 |s_q| err_q,
plus the error of the computed coefficients (the angles 2 pi q al have an
error <= 8u (2 pi q |al| + 4)), plus the rounding of the sum. H = 4, 8, 16,
... until p_upper - p_lower <= 2 % of p_upper, the time limit, or H = 4096.

The width of the interval is about P f(lim) / (H + 1), f the density of T
near lim (the Fejer kernel at the end al of the arc): the method suits p
from about 1e-4 to 1 - 1e-4. The code runs it when the upper bound of
section 3.4 is above 1e-5.

### 3.8 Combination

All bounds are valid at the same time, so the result is the intersection:
max of the lower bounds, min of the upper bounds (with the old bound search
of `rxc.hpp` and the old a priori bound `log_bound`). A stop by the time
limit at any point keeps the bounds found so far: each one is kept as soon as
it is computed.

## 4. Use in table_rxc

With `max_seconds > 0` (times from the start of the call):

1. Chernoff bounds with Hoelder (section 3.4), up to 0.05 `max_seconds`.
2. The exact search, until 0.45 `max_seconds`. When the upper bound of step
   1 (or `log_bound`) is below 1e-10, the search stops after 1 s and the
   result is the bound (the old rule, now with the new bound).
3. If the search stops: Fourier method (section 3.7) if the upper bound is
   above 1e-5, then Chernoff bounds on the lattice (section 3.5), until 0.9
   `max_seconds`; then the old bound search until `max_seconds`, unless the
   interval is narrower than 2 % of p_upper.

With `max_seconds = 0` and the memory limit of the search: the Chernoff
bounds of section 3.4 (fast), then the old bound search (as before); the
lattice methods need a time limit.

Parameters: lattice of at most 2^25 points (1 GB: two complex arrays). The
Fourier plan takes the smallest aliasing goal (1e-5, 1e-4, 1e-3, 3e-3) that
fits and leaves time for about 9 lattice sums.

## 5. Cost

- Section 3.4: one 1-D convolution per unit and per value of s; about 64
  values of s. Less than 0.1 s for N = 1500, 0.5 to 2 s for N = 34104 to
  73129 (16 cells per unit).
- Section 3.5/3.6: per value of z, the kernels (a loop over the box of the
  windows, about 1e5 to 1e8 terms) and c FFTs of n points, n = 2^16 to 2^25:
  0.02 s (N = 1068, 4 x 5) to 4 s (N = 34104, 4 x 4, n = 2^25), one thread.
- Section 3.7: H + 1 lattice sums. H = 16 is enough for most of the tests of
  the dataset.

The exact network search of the same tables did not finish in 25 minutes
for three of them (noparking, 301-2, gov: runs with no time limit, stopped
at 1500 s).

## 6. Tests

`core/tests/test_rxc.cpp` (18393 checks, 0 failures), part 2g: 388 random
tables (r, c <= 4, N <= 53; X^2 and the probability statistic), full
enumeration in long double:

- eps_G >= P(not G) (windows of depth 3 to 14, so G matters);
- Hoelder bound >= E[e^{sT} 1_G] for s in {-1, -0.3, 0.1, 0.3, 0.45};
- lattice bound >= E[e^{sT} 1_G], also with periods so small that the
  aliasing is heavy, and close to it (within 5 %) with small aliasing;
- |computed chi(w) - chi(w)| <= its error bound, and < 1e-8 without
  aliasing;
- p_lower <= p <= p_upper for tail_bounds with each method alone and all
  together, also with 8 frequencies and a lattice of 256 points;
- the Vaaler polynomials: S- <= I <= S+ on 4000 points, H = 1, 4, 13, 64;
- part 2h: table_rxc with max_seconds = 0.02 on 4 x 4, 4 x 3 and 3 x 5
  tables (N = 149 to 170; X^2 and the probability statistic): the interval
  contains the exact p.

With 1200 random cases instead of 400: 55070 checks, 0 failures. The other
C++ test programs pass. `python -m pytest python/tests`: 301 passed. R
(testthat): 955 checks, 0 failures.

## 7. Prototypes

`prototypes/chi_square_comparison.py`: the chi-square model of the Chernoff
bound, of a hybrid (some degrees of freedom exact) and of a linear program on
exponential moments, for the 9 tests with moderate p. It shows why a Chernoff
bound is not enough at p = 0.006 to 0.13 (a factor 8 to 16).
`prototypes/holder_chernoff.py`: the first prototype of section 3.4 (no
windows). `tools/run_table.cpp`: `table_rxc` with a time limit on one table.
`tools/bounds_only.cpp`: the bounds of `rxc_bounds.hpp` alone on the tables
of `tools/tables.txt` (compile with `-DRXCB_TRACE` for the plans and the
bounds at each H). `make_certificates.py`: `certificates.json` (one JSON row
per test) and the table below, from the dataset.

## 8. The 30 tests

Bounds of `table_test(T, "chisq", max_seconds=60)` (r x c rows) or of
`watson_test` (the last 3 rows), as stored in the dataset by `recompute.py`
(the old bounds: the dataset before). Decision: certified at alpha = 0.05.
Time: wall time of the bound call in `results/runs_60s.txt` (a separate run of
the same calls, 6 at a time on a 16-core machine; the dataset keeps the time
of the exact call, 60 = stopped), or of the dataset for the last 3 rows. The
methods: those that gave the final lower and upper bounds ("memory limit" or
"time limit": why the exact search stopped). One JSON row per test with all
the values: `certificates.json`.

| id | shape | N | approx p | old bounds | new bounds | decision at 0.05 | time (s) | methods of the bounds |
|---|---|---|---|---|---|---|---|---|
| random_pmc-175-21 | 3x4 | 9898 | 1.77e-09 | [1.31e-10, 0.0567] | [1.2e-10, 6.02e-08] | significant | 60.0 | (memory limit; lower: none; upper: chernoff-lattice; bound search) |
| random_pmc-232-14 | 4x4 | 34104 | 0.799 | [0.0497, 1] | [0.738, 0.857] | not significant | 59.3 | (time limit; lower: fourier; upper: fourier) |
| random_pmc-232-16 | 4x4 | 34104 | 0.135 | [1.04e-10, 1] | [0.109, 0.165] | not significant | 54.9 | (time limit; lower: fourier; upper: fourier) |
| random_pmc-232-24 | 4x4 | 34104 | 0.0019 | [1.34e-16, 1] | [1.34e-16, 0.029] | significant | 52.9 | (time limit; lower: none; upper: chernoff-hoelder; bound search) |
| random_pmc-232-26 | 4x4 | 34104 | 0.354 | [5.54e-06, 1] | [0.188, 0.569] | not significant | 56.9 | (time limit; lower: fourier; upper: fourier) |
| random_pmc-232-3 | 4x4 | 34104 | 1.66e-65 | [6.71e-254, 1] | [0, 5.9e-18] | significant | 1.0 | (time limit; lower: none; upper: chernoff-hoelder) |
| random_pmc-232-35 | 3x4 | 34104 | 9.39e-13 | [1.61e-17, 0.993] | [0, 4.89e-11] | significant | 1.1 | (time limit; lower: none; upper: chernoff-hoelder) |
| random_pmc-301-2 | 4x5 | 1068 | 0.0222 | [0.001, 0.352] | [0.0219, 0.0222] | significant | 38.5 | (memory limit; lower: fourier; upper: fourier) |
| random_pmc-326-1 | 3x8 | 22093 | 0.00303 | [7.57e-16, 1] | [0.00298, 0.00307] | significant | 60.0 | (memory limit; lower: fourier; upper: fourier) |
| random_pmc-326-7 | 3x7 | 22091 | 9.81e-13 | [8.57e-74, 0.654] | [8.57e-74, 1.52e-10] | significant | 60.0 | (memory limit; lower: none; upper: chernoff-lattice; bound search) |
| random_pmc-678-10 | 3x7 | 2444 | 2.75e-08 | [3.72e-11, 0.147] | [3.72e-11, 7.14e-07] | significant | 60.0 | (memory limit; lower: none; upper: chernoff-lattice; bound search) |
| random_pmc-678-11 | 4x16 | 2419 | 8.81e-23 | [1.4e-63, 1] | [0, 1.76e-17] | significant | 1.0 | (time limit; lower: none; upper: chernoff-hoelder) |
| random_pmc-678-12 | 4x8 | 2419 | 3.11e-13 | [2.89e-36, 1] | [0, 5.96e-11] | significant | 1.0 | (time limit; lower: none; upper: chernoff-hoelder) |
| random_pmc-678-7 | 3x16 | 2442 | 2.32e-94 | [0, 0.187] | [0, 1.16e-17] | significant | 1.0 | (time limit; lower: none; upper: chernoff-hoelder) |
| random_pmc-678-8 | 7x16 | 2442 | 7.24e-29 | [5.56e-73, 1] | [0, 2.62e-17] | significant | 1.1 | (time limit; lower: none; upper: chernoff-hoelder) |
| random_pmc-678-9 | 7x8 | 2442 | 3.95e-09 | [1.2e-32, 1] | [1.2e-32, 1.68e-06] | significant | 60.0 | (time limit; lower: none; upper: chernoff-hoelder; bound search) |
| random_pmc-859-3 | 4x5 | 50825 | 4.7e-251 | [0, 1] | [0, 6.96e-18] | significant | 1.1 | (time limit; lower: none; upper: chernoff-hoelder) |
| random_pmc-859-4 | 5x16 | 50825 | 5.61e-137 | [0, 1] | [0, 2.56e-17] | significant | 1.2 | (time limit; lower: none; upper: chernoff-hoelder) |
| random_pmc-b149-17 | 3x5 | 10157 | 3.59e-10 | [6.03e-13, 0.296] | [6.03e-13, 1.42e-08] | significant | 60.0 | (memory limit; lower: none; upper: chernoff-lattice; bound search) |
| random_pmc-b149-28 | 3x5 | 15449 | 1.02e-21 | [3.4e-25, 0.201] | [0, 6.44e-18] | significant | 1.0 | (time limit; lower: none; upper: chernoff-hoelder) |
| random_pmc-b149-34 | 3x5 | 11051 | 5.27e-28 | [4.6e-32, 0.289] | [0, 5.54e-18] | significant | 1.0 | (time limit; lower: none; upper: chernoff-hoelder) |
| random_pmc-b149-40 | 3x5 | 11144 | 0.000139 | [1.74e-06, 0.287] | [0.000138, 0.00014] | significant | 21.2 | (memory limit; lower: fourier; upper: fourier) |
| random_pmc-b149-5 | 3x4 | 73129 | 1.06e-37 | [2.41e-41, 0.854] | [0, 4.37e-18] | significant | 1.0 | (time limit; lower: none; upper: chernoff-hoelder) |
| random_pmc-b149-6 | 3x5 | 73122 | 1.31e-29 | [2.55e-35, 0.862] | [0, 5.63e-18] | significant | 1.1 | (time limit; lower: none; upper: chernoff-hoelder) |
| medicine_h-akhtar-gov | 4x6 | 1452 | 0.127 | [3.34e-08, 1] | [0.125, 0.128] | not significant | 60.0 | (memory limit; lower: fourier; upper: fourier) |
| medicine_h-akhtar-noparking | 4x4 | 1449 | 0.00592 | [6.71e-05, 0.724] | [0.00596, 0.00611] | significant | 60.0 | (memory limit; lower: fourier; upper: fourier) |
| medicine_h-akhtar-speedtix | 4x4 | 1449 | 3.39e-06 | [1.5e-24, 0.776] | [2.71e-27, 1.14e-05] | significant | 60.0 | (memory limit; lower: none; upper: fourier; bound search) |
| psych_h-anand19_i7 | 4x5 | 366 | 4.25e-07 | [1.75e-10, 0.228] | [2.95e-07, 9.45e-07] | significant | 60.0 | (memory limit; lower: fourier; upper: fourier) |
| econ_h-cruz-1 | 4x5 | 654 | 1.94e-11 | [1.3e-30, 0.526] | [1.25e-30, 1.61e-09] | significant | 60.0 | (memory limit; lower: none; upper: chernoff-lattice; bound search) |
| cvm_h-lesperance16_u2 | k=9 | 121 | 0.0388 | [0.0278, 0.053] | [0.0301, 0.0475] | significant | 6.7 | Watson grid, 2e8 cells |
| cvm_h-humphreys17_marriages_brown | k=4 | 100 | 0.123 | - | [0.0928, 0.0928] | not significant | 0.0 | Brown: lists of the Watson chain (exact) |
| cvm_h-humphreys17_martins_brown | k=8 | 253 | 4.75e-06 | - | [0, 1.24e-05] | significant | 4.8 | Brown: upper bound from Watson's U^2 |

## 9. Brown's U_d^2 (two more rows)

Humphreys and Ruxton (2017, Behav. Ecol. Sociobiol., eq. 4 and 5): with D_j
= O_j - E_j, p_j = E_j / n and Y_j = sum_{i<j} D_i + D_j / 2 (the upper
limit "j = 1" printed in eq. 4 is read as j - 1),

    U_d^2 = (sum p_j Y_j^2 - (sum p_j Y_j)^2) / n + (1/6) sum p_j^2 (1 - p_j / 2) + sum p_j D_j^2 / (12 n).

With S_j = sum_{i<=j} D_i (S_k = 0) and t_j = (p_j + p_{j+1}) / 2: sum p_j
Y_j = sum t_j S_j = A (Watson's A), and sum p_j Y_j^2 = sum t_j S_j^2 - sum
p_j D_j^2 / 4. So U_d^2 = (B - A^2) / n + C0 with B = sum t_j S_j^2 - sum
p_j D_j^2 / 6 and C0 = (1/6) sum p_j^2 (1 - p_j / 2) (checked on both
examples). B has one term per cell that depends on the step of the chain
(D_j = O_j - n p_j, O_j = destination - source), not only on the state. The
lists of the Watson chain add it per step: exact p-value
(`watson_test(..., variant="brown")`). The grid of the Watson chain adds one
shift per destination for all sources; a shift per pair would need a new
kernel. When the lists stop, the package gives the certified upper bound
P(U_d^2 >= u) <= P(U^2 >= u - C0) (since U_d^2 <= U^2 + C0), with p_lower = 0.

- marriages (k = 4, n = 100): U_d^2 = 0.14146, exact p = 0.0928 (lists;
  equal to a full enumeration of the 176851 outcomes). Not significant at
  0.05, as in the paper. The paper gives p = 0.24 by simulation. Other
  readings of eq. 4 give other values (0.042 with the printed upper limit
  "j = 1", 0.032 with sum_{i<=j}); none gives 0.24. With 1000 samples the
  Monte Carlo standard error is 0.009, so 0.24 is 16 standard errors from
  0.0928. The dataset marks the difference as a p inconsistency (column
  p_check) and counts it as a reporting error (reporting_error_manual =
  true). If the constant C0 is removed from the observed statistic only, the
  exact p is 0.226: a possible cause.
- martins (k = 8, n = 253): the lists stop; upper bound 1.24e-5 from U^2.
  Significant, as in the paper (p < 0.001).

Tests: `core/tests/test_ordered.cpp` (the lists equal the enumeration, the
upper bound of the grid is at least the enumeration, and the statistic
equals eq. 4-5 written directly), `python/tests/test_ordered.py`
(`test_brown_lists_exact_grid_upper`) and R `test-tests.R`.
