# Certified bounds for r x c tables when the exact search stops

This note gives the method, the proofs and the results of the bounds in
`core/exactcounts/rxc_bounds.hpp`. `table_rxc` (Python and R:
`table_test(..., max_seconds > 0)`) uses them when its exact search stops.

## 1. Result

There are two bounds:

- **Young's bound** (section 3.4): a Chernoff bound, with Young's inequality
  for the moment generating function. It is cheap (at most about 1 s) and
  gives an upper bound when p is far below the level, and a lower bound
  when p is near 1.
- **The Fourier method** (sections 3.5 to 3.7): the characteristic function
  of the statistic on a periodic lattice, and the trigonometric polynomials
  of Vaaler above and below the indicator of the tail. It gives two close
  bounds when p is near the level or above it.

The 79 published tables of the dataset that have no exact p-value
(`table_test(T, "chisq")`, all at the level 0.05), with
`table_rxc(T, "chisq", 1, max_seconds)` (`table_2xk` for 2 x k), one
process per table, at most 3 at the same time on a shared 16-core machine
(section 8):

| limit | decided | same decision as recorded | Young's bound gives p_upper | the Fourier method gives p_upper | two-sided (p_lower > 0) | sum of the times |
|---|---|---|---|---|---|---|
| 60 s | 79 | 79 | 65 | 14 | 13 | 1078 s |
| 10 s | 79 | 79 | 66 | 13 | 11 | 336 s |

- 49 tables: Young's bound is below 1e-10 (3.4e-18 to 6e-11), so the
  exact search stops after 1 s; time 1.0 to 2.0 s.
- 16 more tables (17 at 10 s): p_upper from Young's bound, 1.5e-10 to
  1.7e-6 (and 0.029 for `random_pmc-232-24` at 10 s; at 60 s the Fourier
  method gives 0.0093 for it).
- 14 tables (13 at 10 s): the Fourier method gives the smallest p_upper
  (6 not significant, p from 0.078 to 0.8; 8 significant, p from 4e-7 to
  0.022). Young's bound alone does not decide 8 of the 79 tables (5 not
  significant; 3 significant, p from 0.003 to 0.022): the Fourier method
  decides them, at 60 s and at 10 s. For example
  [0.00597, 0.00609] (60 s) and [0.00583, 0.00624] (10 s) for a 4 x 4 table
  with N = 1449, and [0.115, 0.157] (60 s) and [0.080, 0.207] (10 s) for a
  4 x 4 table with N = 34104 (approximate p 0.135).

Each interval overlaps the interval that was stored in the dataset (the
same tables, computed before with four bounds): no bound contradicts
another one. For the tables with a small p, the old version had a lower
bound (the old bound search gave p_lower > 0 for 41 tables); now p_lower =
0 for most of them. For the decision, only p_upper < 0.05 counts there.

Before this change, the code also had a Chernoff bound on the lattice and a
second pass of the stopped search ("bound search"). Without them the code is
about 440 lines shorter, and no decision changes. The two hardest tables
(N = 34104, 4 x 4, `random_pmc-232-16` and `random_pmc-232-26`) are now
decided in 10 s (section 4): the exact search stops earlier when the
Fourier method needs the time, the bounds are computed after each
frequency, and the lattice is chosen for the time that is left (2^23 points,
0.9 s per sum, instead of 2^24 or 2^25).

The Watson test and Brown's U_d^2 (two more rows of the same study) do not
use these bounds; section 9 has Brown's U_d^2.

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
the search is done again. The same is done for 1 - p (a lower bound of p,
useful when p is near 1).

### 3.5 The lattice of partial sums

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

Theorem 2. For z = i w (w real), |V - W(z)| <= V_0 - W_G(0), where V_0 is
(1) for z = 0 and W_G(0) >= W0 (1 - eps_G).

Proof. |phi_ij(x)| for z = i w is phi_ij(x) for z = 0, so each term of the
sum in (1) is at most, in modulus, the same term for z = 0; for z = 0 the
terms are >= 0 and their sum is V_0 - W_G(0). By Lemma 2 with z = 0,
W_G(0) = W0 P(G) >= W0 (1 - eps_G).

So the aliased mass is computed (with z = 0), not assumed: a small M only
makes the error larger.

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

Size. The periods are powers of 2, doubled until a Gaussian estimate of the
aliased mass is below a goal delta. The lattice has at most nmax = 2^25
points (two arrays of complex numbers: 1 GB). The number of coordinates is
min(r, c) - 1, so the size grows fast with the smaller dimension. With
balanced totals, a lattice with delta <= 0.05 fits for N up to about: 10^7
(3 rows), 40000 (4 rows), 2650 (5 rows), 680 (6 rows), 200 (7 rows); none
for 8 rows or more (rows: the smaller dimension). When no lattice fits,
only Young's bound is left: the result is valid, and the text of `method`
ends with "lattice too large". In the dataset, no lattice fits for 4 of the
79 tables (7 x 16 and 7 x 8 with N = 2442, 5 x 5 and 5 x 16 with N =
50825); Young's bound decides all 4 (it is below 1e-5, so the Fourier
method is not tried and the text does not say it).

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
G) <= 1e-4 times the target (Young's bound of the lower tail); P is such
that P(T̂ >= T0 + P, G) <= 1e-4 times the target (Young's bound of the
upper tail); both tails are then bounded again at the chosen T0 and P (with
the same s). The target is min(p_upper, 1 - p_lower) of Young's bound. chi_0 = P(G) is in
[1 - eps_G, 1] and the code takes the end that makes the bound larger (upper)
or smaller (lower). The chi_q come from the lattice (section 3.6), q = 1 ...
H, with chi_{-q} = conj(chi_q); the error of the sum is sum_q 2 |s_q| err_q,
plus the error of the computed coefficients (the angles 2 pi q al have an
error <= 8u (2 pi q |al| + 4)), plus the rounding of the sum. The bounds of degree H are computed
after the frequency H, for H = 1, ..., 16 and then each time that H has
grown by 1/16 (a stop at the time limit keeps the bounds of the last H),
until p_upper - p_lower <= 2 % of p_upper, the time limit, or H = 4096. A
new frequency is not started when the time of the last one is more than
the time that is left.

The width of the interval is about P f(lim) / (H + 1), f the density of T
near lim (the Fejer kernel at the end al of the arc): the method suits p
from about 1e-4 to 1 - 1e-4. The code runs it when the upper bound of
section 3.4 is above 1e-5.

### 3.8 Combination

Both bounds are valid at the same time, so the result is the largest lower
bound and the smallest upper bound. A stop by the time limit at any point
keeps the bounds found so far: each one is kept as soon as it is computed.

## 4. Use in table_rxc

With `max_seconds > 0` (times from the start of the call):

1. Young's bound (section 3.4), at most 0.1 `max_seconds`. Then the plan of
   the Fourier method (windows, tilt and lattice).
2. The exact search. When Young's upper bound is below 1e-10, the search
   stops after at most 1 s: the decision does not depend on the exact value.
   Else the search stops when the time left is the time that the Fourier
   method needs: 1000 lattice sums (estimated from the size of the
   lattice), at most 0.8 `max_seconds`. When the Fourier method cannot be
   used (no lattice fits, or Young's bound is below 1e-5), the search has
   all the time.
3. When the search stops (time, or the memory limit of 1e8 transitions):
   the Fourier method until `max_seconds`, or until the interval is narrow
   (width <= 2 % of p_upper).

With `max_seconds = 0`, only the memory limit stops the search; steps 1 and
3 then run after it, without a time limit (H up to 4096).

Choice of the lattice. A small lattice is fast but has a large aliased mass
delta. The error of the bounds is about 2 delta + target / H, where H is the
number of lattice sums that fit in the time of the method. The plan tries
delta = 1e-5, 1e-4, 1e-3, 1e-2 and 5e-2 and keeps the lattice with the
smallest value. The time of a sum is estimated as 1e-9 s times
U n (log2 n + 4) plus the number of kernel terms (U units, n points); the
measured time was 0.5 to 1 times this estimate.

Why these values. The Fourier method with H sums gives an interval of
width about P f(lim) / H; for the tables of the dataset, H from 8 to 32
decides, and H near 1000 gives the 2 % width. The exact search was useful
only for tables that it finishes in a few seconds; the tables of the
dataset that need the Fourier method do not finish in 25 minutes. With 0.8
`max_seconds` for the Fourier method, the two tables with N = 34104 get
about 9 sums at 10 s, enough for H = 8. The old code at 10 s (0.45
`max_seconds` for the search, bounds at H = 4, 8, 16, ...) gave [0, 0.45]
for `random_pmc-232-16` (H = 4) and [5.5e-6, 1] for `random_pmc-232-26`
(a lattice of 2^25 points, no bound of the Fourier method).

## 5. Cost

- Young's bound: one 1-D convolution per unit and per value of s; about 64
  values of s. Less than 0.1 s for N = 1500, up to 1 s for N = 2283214
  (2 x 5).
- One lattice sum (section 3.5): the kernels (a loop over the box of the
  windows, about 1e5 to 1e8 terms) and U FFTs of n points, n = 2^14 to 2^25:
  1 ms (n = 2^14, 3 x 6) to 0.9 s (n = 2^23, 4 x 4, N = 34104), one thread.
  The FFT takes most of the time for the large lattices. A version of the
  FFT that copies blocks of lines to a buffer (for the cache) was not
  faster on this machine, so the FFT is unchanged.
- The Fourier method: H + 1 lattice sums.

## 6. Tests

`core/tests/test_rxc.cpp` (13033 checks, 0 failures):

- part 2f: `table_rxc` with the exact search stopped at many points
  (`detail_rxc::max_transitions` = 0, 5 or 50), with a time limit of 0.02 s
  or without a time limit: 400 random tables (r = 2..4, c = 3..5, N = 8 to
  77; X^2 and the probability statistic), 648 stopped searches, p from
  1.6e-30 to 0.998: p_lower <= p <= p_upper (exact p from the exact
  search). p_lower > 0 for 451 of them; the Fourier method gave a bound for
  485.
- part 2g: 384 random tables (r, c <= 4, N <= 53), full enumeration in long
  double: eps_G >= P(not G) (windows of depth 3 to 14, so G matters);
  Young's bound >= E[e^{sT} 1_G] for s in {-1, -0.3, 0.1, 0.3, 0.45}; the
  lattice sum for z = 0 is >= P(G), and close to it with small aliasing;
  |computed chi(w) - chi(w)| <= its error bound (also with periods so small
  that the aliasing is heavy), and < 1e-8 without aliasing; p_lower <= p <=
  p_upper for Young's bound alone, with the Fourier method, and with 8
  frequencies and a lattice of 256 points; the Vaaler polynomials: S- <= I
  <= S+ on 4000 points, H = 1, 4, 13, 64.
- part 2h: `table_rxc` with max_seconds = 0.02 on 4 x 4, 4 x 3 and 3 x 5
  tables (N = 149 to 170): the interval contains the exact p.
- part 4: a 6 x 6 table (N = 1455) and a 5 x 16 table (N = 80401) with
  max_seconds = 0.05: no lattice fits, and `method` says it.

`core/tests/test_tails.cpp` and `core/tests/test_ranks.cpp` pass. The exact
p-values of 1200 random tables (600 tables, both statistics, 2 x 2 to 5 x
6, p down to 7.5e-203) are equal before and after this change to a
relative 3.5e-15.

## 7. Prototypes and tools

`prototypes/chi_square_comparison.py`: the chi-square model of the Chernoff
bound, of a hybrid (some degrees of freedom exact) and of a linear program on
exponential moments, for the 9 tests with moderate p. It shows why a Chernoff
bound is not enough at p = 0.006 to 0.13 (a factor 8 to 16).
`prototypes/holder_chernoff.py`: the first prototype of section 3.4 (no
windows). `tools/run_table.cpp`: `table_rxc` with a time limit on one table.
`tools/bounds_only.cpp`: the bounds of `rxc_bounds.hpp` alone on the tables
of `tools/tables.txt` (mode 0: Young's bound; 1: also the Fourier method;
compile with `-DRXCB_TRACE` for the bounds at each H).
`make_certificates.py`: `certificates.json` (one JSON row per test) and a
table, from the dataset.

## 8. The 79 tables

The tables of `data/published_tests` with `table_test(T, "chisq")` and no
exact p-value (`exact_status` not "ok"), level 0.05 for all. Bounds of
`table_rxc(T, "chisq", 1, max_seconds)` (2 x k: `table_2xk`) at 60 s and at
10 s; time: wall time of the call. "Stored": the interval in the dataset
before this change (four bounds). "lower, upper": the bound that gave each
side. All decisions are equal to the stored ones (73 significant, 6 not
significant).

The 48 tables not listed: Young's upper bound is below 1e-10 (from 3.8e-18
to 6e-11), time 1.0 to 1.2 s at 60 s and at 10 s.

| id | shape | N | approx p | stored bounds | 60 s: bounds | time (s) | lower, upper | 10 s: bounds | time (s) | lower, upper |
|---|---|---|---|---|---|---|---|---|---|---|
| random_pmc-232-14 | 4x4 | 34104 | 0.799 | [0.738, 0.857] | [0.752, 0.845] | 59.7 | fourier, fourier | [0.668, 0.919] | 9.7 | fourier, fourier |
| random_pmc-33-2 | 3x6 | 3308 | 0.42 | [0.244, 0.501] | [0.416, 0.424] | 58.1 | fourier, fourier | [0.416, 0.424] | 8.7 | fourier, fourier |
| random_pmc-232-26 | 4x4 | 34104 | 0.354 | [0.188, 0.569] | [0.309, 0.404] | 59.2 | fourier, fourier | [0.229, 0.504] | 9.6 | fourier, fourier |
| random_pmc-232-16 | 4x4 | 34104 | 0.135 | [0.109, 0.165] | [0.115, 0.157] | 59.0 | fourier, fourier | [0.0796, 0.207] | 9.7 | fourier, fourier |
| medicine_h-akhtar-gov | 4x6 | 1452 | 0.127 | [0.125, 0.128] | [0.125, 0.128] | 38.1 | fourier, fourier | [0.123, 0.13] | 10.0 | fourier, fourier |
| random_pmc-b149-11 | 3x5 | 10702 | 0.0783 | [0.0537, 0.154] | [0.0773, 0.0789] | 59.2 | fourier, fourier | [0.0773, 0.0789] | 9.1 | fourier, fourier |
| random_pmc-301-2 | 4x5 | 1068 | 0.0222 | [0.0219, 0.0222] | [0.0218, 0.0223] | 25.1 | fourier, fourier | [0.0216, 0.0224] | 10.0 | fourier, fourier |
| random_pmc-232-24 | 4x4 | 34104 | 0.0019 | [1.34e-16, 0.029] | [0, 0.00931] | 59.6 | none, fourier | [0, 0.029] | 8.7 | none, young |
| medicine_h-akhtar-noparking | 4x4 | 1449 | 0.00592 | [0.00596, 0.00611] | [0.00597, 0.00609] | 45.4 | fourier, fourier | [0.00583, 0.00624] | 10.0 | fourier, fourier |
| random_pmc-326-1 | 3x8 | 22093 | 0.00303 | [0.00298, 0.00307] | [0.00299, 0.00306] | 48.6 | fourier, fourier | [0.00292, 0.00313] | 10.0 | fourier, fourier |
| random_pmc-b149-40 | 3x5 | 11144 | 0.000139 | [0.000138, 0.00014] | [0.000138, 0.000141] | 16.8 | fourier, fourier | [0.000137, 0.000141] | 10.0 | fourier, fourier |
| random_pmc-347-21 | 3x4 | 20027 | 1.71e-05 | [1.23e-05, 0.000208] | [2.02e-06, 4.06e-05] | 12.2 | fourier, fourier | [1.95e-06, 4.08e-05] | 10.0 | fourier, fourier |
| medicine_h-akhtar-speedtix | 4x4 | 1449 | 3.39e-06 | [2.71e-27, 1.14e-05] | [6.32e-07, 9.09e-06] | 60.0 | fourier, fourier | [0, 4.55e-05] | 10.0 | none, fourier |
| random_pmc-678-10 | 3x7 | 2444 | 2.75e-08 | [3.72e-11, 7.14e-07] | [0, 1.69e-06] | 4.9 | none, young | [0, 1.69e-06] | 4.7 | none, young |
| random_pmc-678-9 | 7x8 | 2442 | 3.95e-09 | [1.2e-32, 1.68e-06] | [0, 1.68e-06] | 60.0 | none, young | [0, 1.68e-06] | 10.0 | none, young |
| psych_h-anand19_i7 | 4x5 | 366 | 4.25e-07 | [2.95e-07, 9.45e-07] | [2.79e-07, 9.62e-07] | 34.3 | fourier, fourier | [0, 2.67e-06] | 10.0 | none, fourier |
| rxc_h-hein-1 | 4x5 | 887 | 8.64e-11 | [3.3e-10, 0.000118] | [0, 8.41e-07] | 16.9 | none, young | [0, 8.41e-07] | 10.0 | none, young |
| ext_smallp-hh_ferritin | 2x10 | 207855 | 2.65e-16 | [4.45e-09, 2.84e-08] | [0, 4.64e-07] | 60.5 | none, young | [0, 4.64e-07] | 10.0 | none, young |
| random_pmc-b149-33 | 3x4 | 11091 | 2.66e-09 | [1.29e-09, 0.000241] | [0, 2.15e-07] | 16.6 | none, young | [0, 2.15e-07] | 10.0 | none, young |
| random_pmc-33-3 | 3x5 | 3308 | 7.01e-10 | [8.89e-10, 0.000153] | [0, 1.26e-07] | 7.7 | none, young | [0, 1.26e-07] | 7.7 | none, young |
| random_pmc-175-21 | 3x4 | 9898 | 1.77e-09 | [1.2e-10, 6.02e-08] | [0, 8.39e-08] | 9.4 | none, young | [0, 8.39e-08] | 9.5 | none, young |
| random_pmc-326-4 | 3x4 | 22030 | 1.45e-09 | [3.76e-10, 0.000442] | [0, 7.02e-08] | 17.0 | none, young | [0, 7.02e-08] | 10.0 | none, young |
| random_pmc-b149-17 | 3x5 | 10157 | 3.59e-10 | [6.03e-13, 1.42e-08] | [0, 2.04e-08] | 7.3 | none, young | [0, 2.04e-08] | 6.8 | none, young |
| random_pmc-343-8 | 2x8 | 12927 | 2.17e-10 | [1.01e-10, 2.25e-09] | [0, 8.89e-09] | 60.1 | none, young | [0, 8.89e-09] | 10.1 | none, young |
| random_pmc-b149-22 | 3x5 | 14619 | 2.62e-11 | [9.58e-11, 2.88e-05] | [0, 6.36e-09] | 60.2 | none, young | [0, 6.36e-09] | 10.0 | none, young |
| econ_h-cruz-1 | 4x5 | 654 | 1.94e-11 | [1.25e-30, 1.61e-09] | [0, 4.39e-09] | 12.3 | none, young | [0, 4.39e-09] | 10.0 | none, young |
| random_pmc-b149-16 | 3x4 | 10153 | 1.87e-11 | [1.56e-11, 0.000232] | [0, 3.26e-09] | 12.4 | none, young | [0, 3.26e-09] | 10.0 | none, young |
| econ_h-cruz-2 | 4x5 | 654 | 1.94e-11 | [3.18e-17, 0.000167] | [0, 1.59e-09] | 20.3 | none, young | [0, 1.59e-09] | 10.0 | none, young |
| random_pmc-326-7 | 3x7 | 22091 | 9.81e-13 | [8.57e-74, 1.52e-10] | [0, 1.71e-10] | 15.1 | none, young | [0, 1.71e-10] | 10.0 | none, young |
| random_pmc-175-19 | 3x4 | 9898 | 1.64e-12 | [1.33e-13, 0.0085] | [0, 1.53e-10] | 10.4 | none, young | [0, 1.53e-10] | 10.0 | none, young |
| random_pmc-133-1 | 2x5 | 2283214 | 0 | [0, 0] | [0, 3.79e-18] | 2.0 | none, young | [0, 3.79e-18] | 2.0 | none, young |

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
