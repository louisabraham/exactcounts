# Other certified bounds for r x c tables (prototypes, not used for results)

A second study of the same 30 published tables, kept for reference. None of
these programs is used by the package or for a number of the paper.

- `moments.py`: exact moments E[(X^2)^m], m <= K, of Pearson's X^2 under the
  law of a table with fixed margins, in rational arithmetic. Factorial
  moments: E[prod (x_ij)_(a_ij)] = prod_i (n_i)_(A_i) prod_j (c_j)_(B_j) / (N)_S
  (A_i, B_j: row and column sums of a; S: its total); each power of a cell
  term is written with falling factorials (Stirling numbers of the second
  kind); a dynamic programming over the cells adds the terms.
- `moment_bound.py`: p = P(X^2 >= t) <= E[q(X^2)] for
  q(x) = (x/t)^e prod_l ((x - a_l)/(t - a_l))^2 (rational roots a_l < t found
  by a numerical search; the bound itself in exact arithmetic).
- `moment_lower.py`, `lower_cert.py`: a lower bound from a polynomial below
  the indicator of [t, oo) on [0, X] (its error bounded by its Bernstein
  coefficients, in exact arithmetic) and a moment of high order above X.
- `binmitm.cpp`: binned meet in the middle over the columns (partial X^2
  rounded up for the upper bound and down for the lower bound).
- `results_30_tests.json`: the results on the 30 tables (29 decided: the
  moment bounds decide the tables whose p is far from 0.05; the binned
  method decides two tables of moderate size; the table random_pmc-232-16
  stays undecided with these methods: [0.0156, 0.454]).
- `test_moments.py`, `check_mom.py`, `check_bin.py`: checks against exact
  p-values on small tables.

The methods of `rxc_bounds.hpp` (see ../../README.md) decide all 30 tables,
within the 60 s protocol, so these prototypes were not integrated.
