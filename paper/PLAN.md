> Note (2026-12-17): the paper is now two papers, `methods.tex` and `review.tex` (see README.md). This plan is the design of the paper before the split.

# Redesign: "Computing p-values for count data: fast exact algorithms and a review of current practice"

## Thesis (one sentence)

Every usual test on counts has the same null model, independent cells
conditioned on their total, and three ways to sum over this model (rows, two
groups, a chain) make the exact p-value cheap for every test size that we
find in published research, so approximations are no longer needed.

## One model

A table of counts X = (X_1..X_k) with independent cells X_i ~ f_i, conditioned
on sum X_i = n.

| Test                             | Cell law f_i                   | Conditioned law                 |
| -------------------------------- | ------------------------------ | ------------------------------- |
| Goodness of fit                  | Poisson(s pi_i)                | multinomial                     |
| 2 x k table, rank test with ties | Binomial(c_i, q)               | multivariate hypergeometric     |
| r x c table                      | product of the above over rows | product of hypergeometric draws |
| Ordered categories (KS, CvM, AD) | Poisson or Binomial            | multinomial or hypergeometric   |

Statistic types: separable convex (X², G, Cressie-Read, probability, rank
sum), cumulative (KS, CvM, AD), other.

## Three ways to sum (one section, one figure)

1. Rows: merge two cells; given their sum, the split has a closed form
   (binomial or hypergeometric), and convexity makes the set an interval.
   Cost n^((k-2)/2); lower bound: no method that adds rows does better.
2. Two groups: split the cells in two groups; given the group sums, the
   groups are independent; sort one list, look up the other.
   Cost n^(ceil(k/2)/2) log n; r x c tables with a vector key.
3. Chain: condition cell by cell; the state is the cumulative count (and the
   partial statistic). Exact for KS and for boxes, certified bounds for
   CvM / AD. It is also how the network algorithm of fisher.test works.

The same sums give the CDF, critical values and power (one paragraph).

## Reader questions -> sections

1. Why care, and what is the answer? Intro + hero figure (F1).
2. Is my test covered? Section 2: the model and Table 1 (tests as instances).
3. How does it work? Section 3: the three ways to sum, figure F2.
4. Is it correct and fast, for all tests? Section 4: one protocol for all
   families: correctness table T2, scaling F3, frontier F4.
5. Does it matter in published work? Section 5: one analysis of all 1 045
   tests with counts (all families together), plus the 377 sizes without
   counts: sizes vs frontier, approximation vs exact, reporting errors,
   wrong tools.
6. What should I use? Section 6: one recommendation table.
7. Limits. Appendix: proofs, protocol, extra tables.

## Experiments (one protocol for all)

Protocol: one thread; observation drawn under H0 with the median statistic
(p near 0.5), and a second set with p near 1e-6; median over 5 draws; each
call stops at 60 s; same existing tool for each family (ExactMultinom,
fisher.test, wilcox.test exact, KSgeneral).

- E1 correctness: one script, every method against full enumeration in exact
  rational arithmetic -> table T2 (max abs and relative error by family).
- E2 scaling: time against n by family (GOF k = 3..8, 2 x k, 3 x c, rank
  ties, KS), ours and existing, with the predicted slope -> figure F3.
- E3 frontier: largest n solved in 1 s, by family and k, ours and existing
  -> figure F4, and the lines of F1.
- E4 review: no new tool runs; all figures from the dataset.

## Figures

- F1 (hero, intro): published test sizes (n against k, one panel per family;
  filled = counts public, open = size only) with the 1 s frontier of the
  existing tools and of ours.
- F2: the three ways to sum on one small example (rows, two groups, chain).
- F3: time against n, small multiples by family, slopes vs theory.
- F4: frontier, max n in 1 s against k.
- F5: approximate vs exact p-value for all published tests, by family, and
  the error ratio (two panels).
- F6: time of the existing tool vs ours on published tests.

## Out of the main text (simple ideas first)

Watson U² (4 tests, complex state), Barnard/Boschloo (targeted searches only),
any event to within eps, the maximum-|z| box test (one line under the chain),
power calculations (one paragraph).
