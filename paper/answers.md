---
title: "Answers to the review of 2026-11-29"
geometry: margin=2.2cm
fontsize: 10pt
---

Each item of `Review.md` is listed in order. **Done** = edited in `main.tex`. **Answer** = reply to a question. **Open** = needs your decision or is not finished.

# Abstract

- **Done.** No "cell", no "one property", no method names. The improvements are stated as costs before → after. Removed "With one benchmark … with 3 levels" and "random sample of 400".
- **Done.** "25%" is now "%@ERRPCT@% of the papers … print a statistic or a p-value that does not agree with their own counts" (the base is the papers of the random sample that apply a test to printed counts).
- **Done.** Added the share of published tests that an exact tool solves in 10 s: %@EXPCT@% with the existing tools, %@OURPCT@% with ours.

# Introduction

- **Done.** Contributions rewritten as you listed them (algorithms; dataset; Monte Carlo is harmful, existing exact tools are often sufficient but not well known, ours solve more and fix their precision), with your closing argument about doubt.
- **Done.** Removed the three paragraphs (one model, three ways to sum, review).
- **Done.** New Section 1.1 gives the formula of every test (goodness of fit, power-divergence family, probability ordering, tables, Mann–Whitney with mid-ranks, KS, Cramér–von Mises and Anderson–Darling, Barnard/Boschloo), the usual approximation of each, and the Monte Carlo estimator. New Table 1 maps each test to the R and SciPy functions (checked against R 4.6 and SciPy 1.18 sources). Section 1.2 explains the previous exact methods.
- Facts found while checking, now in the paper: R 4.6.0 `wilcox.test` is exact with ties for n < 50; SciPy `fisher_exact` takes r × c tables since 1.15 but uses Monte Carlo by default; XNomial, ExactMultinom, coin and dgof compute Monte Carlo p-values as #/B, which can return 0.

# Section 2 (now "Unified mathematical framework")

- **Done.** Renamed. "Cell" is no longer used for the model: we use "category" and "count". "Cell" remains only for the cells of a contingency table.
- **Done.** Tables with fixed totals are defined before use (2 × k, then r × c with its formula as a product of hypergeometric draws).
- **Done.** "A" is defined in Lemma 1 as any set of categories, and the sentence after the lemma names the three choices of A.
- **Done.** New Section 2.3: the p-value as a recursion over the counts, full enumeration (n^(k−1)), pruned enumeration (n^((k−1)/2), Resin's proof).
- **Done.** Table 2 (the old Table 1): the "cells" column is removed; columns added for the usual approximation, the existing tool with its cost, and ours with its cost.

## 2.2 Questions

**Is the margin common, or a numerical trick?** Answer: it is common and needed. Every exact tool we checked has one: R `fisher.test` relative 1e-7 (2 × 2) and 3.45e-7 on the log-probability (network algorithm); ExactMultinom relative 1e-8; XNomial 1e-10; SciPy `fisher_exact` and `permutation_test` about 1e-14; R `chisq.test(simulate.p.value = TRUE)` 64 × machine epsilon. SciPy `barnard_exact` has none. EMT uses an absolute 1.5e-8 on probabilities, which is wrong when the observed probability is below 1e-8. The paper now says this in Section 2.2.

**Separable convex and submodularity; can we extend to submodular functions?** Answer:

- A separable convex function on ℤ^k is M♮-convex (Murota 2003); on the simplex {Σx = n} it is M-convex. Fox's greedy method is the special case of M-convex minimization. M♮-concave functions are submodular, but not the converse.
- So "submodular" is the wrong direction: submodularity alone does not give convexity along the directions e_i − e_j, and our lemmas need that. The right general class is M♮-convex (equivalently, the negative of a gross-substitutes valuation).
- What extends to M-convex statistics: Lemma 2(b) (one interval per row), because an M-convex function is convex along each direction e_i − e_j; and Lemma 2(a), because the minimum over the first c counts with a fixed sum (aggregation) keeps M♮-convexity. So **rows** would extend. The cost of the greedy minimization becomes the cost of M-convex minimization, not Fox's one-unit steps.
- What does not extend: **meet in the middle** needs T to be a sum of a term of each group; **dynamic programming** needs a small state.
- An example of a non-separable M♮-convex statistic: a laminar convex function, Σ_c a_c(S_c − nΠ_c)², which is the Cramér–von Mises statistic. So rows could apply to Cramér–von Mises. We did not prove or implement this. Caution: the sublevel sets of T are not M-convex sets (counterexample T = Σ(x_i − 2)², x = (4,1,1), y = (3,3,0), level 6), so the proof must use the function, not its level sets.
- **Open:** do you want this as a remark in the paper (one paragraph), or only here?

**"Include the definitions of the other tests, like the power".** Done as you answered ("the power from 6.5"): the power of a test is now defined with formulas in Section 3.5 (paragraph "Power"), with the G*Power approximation and Monte Carlo for comparison. The power-divergence family is also defined (equation 2).

# Figure 2

- **Done.** Panel (a) is kept. New panels: (b) the recursion tree for k = 4, n = 3 (20 outcomes) and the same tree cut at the level of y_3 by rows (10 binomial terms); (c) meet in the middle: the outcomes of the two groups for each value of M_A, joined; (d) dynamic programming: the states (c, S_c) where the paths of the recursion merge.
- **Done.** "Two groups" is now "meet in the middle" and "chain" is now "dynamic programming" everywhere.

# Section 3 (now "Techniques for algorithmic improvement")

- **Done.** New preamble: what each technique uses (which set A of Lemma 1), what it removes from the recursion, its condition, and the intuition (closed form of the split of two merged categories; independence of two groups given their totals; a state that summarizes the past).
- **Does the complexity depend on the p-value?** Yes. The cost depends on p through the radius ρ of S. New Lemma (Radius and p-value): ρ² ≤ C·n·log(e/p) (Bernstein's inequality; Hoeffding 1963 for the hypergeometric law). New Corollary: rows cost O(min(n, √(n log(e/p)))^(k−2)) and meet in the middle O(min(n, √(n log(e/p)))^⌈k/2⌉ log n). So the cost grows with log(1/p), not with 1/p. When log(1/p) is of order n the bound is O(n^(k−2)), the extreme case (p ≥ π_min^n). The tail pass for p < 1e-3 costs a factor √(n log n) more in today's code (Proposition in Appendix A); see 'Code' below.
- **Lemma 2.** "Each row meets" is replaced: a row is defined (outcomes with the same y_3 … y_k; it is not a row of a table), and the lemma says "in each row, the outcomes of S are those with a ≤ y_2 ≤ b". (b) now comes first as (a), with the use of each part stated after the lemma.
- **Is (b) already used by Resin?** Answer: no. Resin (2023, and the CRAN code) visits every outcome of each shell and tests each one; his convexity argument is only for the stopping rule. Bejerano et al. (2004) use intervals of the next count, but from bounds on the statistic, and still visit each outcome in them. Neither uses a closed form for the last two counts. Now in the paper.
- **O(log n) vs O(1).** Rewritten: a simple implementation costs O(log n) per end and O(ρ) terms per row; the four changes make the average cost per row O(1) (amortized).
- **"Row" term.** Kept, with a definition, as you answered.
- **Do we sort the variables by probability?** Answer: yes, by decreasing probability, so that the two merged categories are the two largest: the rows are then as long as possible and save the most. The sort also bounds the walk to the minimizer (Lemma 7). Resin sorts the same way ("for optimal performance", no reason given); Bejerano et al. found by experiment that this order is fastest. Now in the paper.
- **Theorem 1.** The text after it now says: pruned enumeration visits ρ^(k−1) outcomes; rows replace the last level of the recursion by one term per node, which removes one factor ρ.
- **Done.** Removed "The methods of Section 2.3 …" and Proposition 1 (lower bound) with its proof.

## 3.2 Meet in the middle

- **Convex or separable?** Answer, now stated in the paper: the decomposition needs only a separable statistic. Convexity is used only to list each group with the loops of rows (pruning).
- **Done.** W_r is removed. The product decomposition of Pr(X = y) over A and B is written before P(S).
- **Do we need Horowitz–Sahni?** Answer: meet in the middle is a general technique (also Diffie–Hellman 1977, double encryption). Horowitz–Sahni is the closest: subset sum / knapsack, split the items in two halves, list and sort the sums of one half, search it for each sum of the other. Our use adds the key r (independence only given the totals) and a sum of probabilities over a prefix in place of an existence test. The paper now cites both and says this.

## 3.3 Dynamic programming

- **Done.** The section separates three cases: exact dynamic programming on partial counts (KS), exact dynamic programming on the partial statistic, and binning (term chosen: "binning"). Equation (8) gives the general recursion: add the counts one at a time and update the state.
- **Done.** D is recalled.
- **Done.** Binning against Monte Carlo: cost O(1/ε) with a certified width against O(1/ε²) samples with a random error.
- **Watson (old 6.1)** merged here.
- **PR #1.** Done (real integration, not a plain merge). An agent reviewed the code: one method name for CvM and Watson ("auto" | "lists" | "grid"), wider Watson keys (a merge error could pass the tie tolerance), one shared row function for the goodness-of-fit chain, a smaller tie margin (1e-15·(k+4)·S; the lists are now exact in 280 of 285 cases against 108), R tests fixed (90 failures) and roxygen docs, CI for the chain test. Tests: C++ with ASan/UBSan, Python 202 passed, R CMD check 952 passed. Merged as fd3388d, pushed, PR #1 closed with a comment. The paper now describes exact lists, then binning, with the measured width ≈ (k−2)·p·log(1/p)/G and the cost per value (Section 3.3).

## 3.4 (DP and meet in the middle together)

- **Done.** Rewritten with formulas: the state R^(j) of remaining row totals, the column law (hypergeometric), the separable form of X² over columns, the join formula, the bounds; for rank tests the state (j, s) and the join formula.

## 3.5 Other quantities

- **Done.** Says that all items are implemented.
- **Small p-values.** Answer: no full enumeration. A second pass visits the same nodes as the pass over S, and adds at each node its probability times the binomial tails outside the visited interval. So it has the same cost as the first pass. Now written in the paper.
- **Loader.** Now written with the formula (Stirling error δ and the deviance term D) and why it keeps full precision.
- **Chernoff.** Now written with the inequality and its derivation (Poisson counts conditioned on the sum; Markov's inequality on e^(sT); the tilt u), from the code.

# Section 4

- **Done.** Renamed "Our algorithms are the fastest exact methods". The frontier table is now in Appendix C, and the text says so. Its entries show 2^23, not 8388608+.
- **Open:** the benchmark times are from before the integration of PR #1; I re-run them on this machine at the end (see below).

# Section 5

- **Done.** No code paths in the text (removed `data/published_tests` and `experiments/bench/correctness.py`).
- **Why 400 papers; why 2025?** Answer: 400 was the size chosen for the first round. 2025 was the last complete year when the sample was drawn. The sample now has 1 034 papers: ranks 1–870 of the same draw (2006–2025), plus a second stratum of 164 papers with the same sampling rate for the papers with a PMC number above 12 600 000 (2026 and the last 2025 papers). Reading all 1.7 million papers is not possible: every paper is read by an agent.
- **Field audits, "at most 6 per paper".** Answer: it was a cutoff of the protocol (the first 6 tests in the order of the text). It is removed: every test is now kept, in the random sample, the field audits and the targeted searches.
- **"To the last printed digit".** Answer, now in the paper: a printed value agrees if the recomputed value, rounded to the printed number of digits, gives the printed value (p = 0.03 agrees with [0.025, 0.035)), or if the relative difference is below 5%.
- **Method quotes.** Done: two new columns, `method_quote` (the words of the paper, verbatim) and `method_quote_location`, for every test.
- **Why 388?** Answer: Of the first 400 drawn papers, 12 were not research papers (reviews, editorials, trial protocols, correction notices), and 388 were research papers. In the new sample of 1 034 papers, 25 are not research papers (status `not_research`), so 1 009 are research papers.
- **Done.** The columns of the dataset are listed in Section 5.1.
- **Figure 4.** Done: labels "our package is faster", "the existing tool is faster", "only our package solves the test" (shaded band), "our package stopped".
- **Large tests that no tool solves.** Done: Section 5.2 now gives the convergence rates of the χ² approximation (Yarnold 1972: between n^(−1/2) for k = 2 and n^(−1) for k ≥ 6) and the new Figure 6 (error against n). Exception: KS on discrete data, whose limit is not the Kolmogorov law at any n.

## 5.3

- **Done.** New Figure 6: error of the approximation against n, separately for p_e ≥ 1e-3 (absolute error) and p_e < 1e-3 (relative error). %@ERRSIZE@%
- **Done.** Results are given for all sources together, split at p_e = 1e-3 (yes, it makes sense: below 1e-3 the approximation cannot change a decision at 0.05, and only its relative error matters). The confidence intervals still come from the random sample only.
- The continuous Kolmogorov law is now explained in Section 1.1.

## 5.4

- **Methods recorded.** Done with the quotes (above).
- **What does Bagwell report?** Answer: Bagwell et al. (2023) test 1:1:1:1 and 1:1:1 segregation ratios with R's `chisq.test` and print X² = 178.22, p < 2.2e-16 (the bound that R prints). The exact p-value is 1.4e-33; ExactMultinom gives 3.9e-14. Now in the paper.
- **SciPy usage.** Measured with full-text searches of Europe PMC (open access, 2006–2026, 29 Nov 2026): `kstest` 127 papers, `ks_2samp` 43, `mannwhitneyu` 145, `chi2_contingency` 97, `fisher_exact` 90, `cramervonmises` 0, `barnard_exact` 0, against R `ks.test` 368, `chisq.test` 1 109, `fisher.test` 1 383, `wilcox.test` 2 810. In the dataset, only 3 rows name SciPy. **Open:** I did not measure how many of the `kstest` papers use discrete data.
- **X² vs probability.** Done: new Section 5.4 with Figure 7. %@ORD@%

# Section 6 (removed; its parts moved)

- **Done.** The "three ways to sum" paragraph is removed.
- 6.1 Watson → Section 3.3. 6.2 Barnard/Boschloo → Section 3.6, rewritten with the formula, the role of rows, and the comparison with SciPy (`scipy.stats.barnard_exact`, named).
- **6.3 (largest standardized count): do you agree to drop it?** Yes, I agree: it is one paragraph about one tool for few published tests, and the error that matters there (no correction for multiple tests) is not about exact computation. Dropped, also from the recommendations.
- 6.4 → Section 3.7, with the cost of both methods as a function of ε: listing O(k(n log(1/ε))^((k−1)/2)), certified; Monte Carlo O(k/ε²), random.
- 6.5 Power → Section 3.5, with formulas and the comparison with G*Power and Monte Carlo.

# Section 7

- **Done.** The table is replaced by one paragraph per test. Recommendation 3 ("check") is removed.

# Section 8

- **Done.** Removed "large k" and "review"; kept "small values".
- **Proofs.** Done as you asked: the limitation is now in the theorem statements, not in the Limits. Theorems 1 and 2 are now proved for the multinomial law and for the hypergeometric law of a 2 × k table when all totals grow in proportion to N (law (H)), with the dependence on p (above). The old condition ρ ≤ c₀n is removed. The statement of Theorem 1 says that it is not proved for the linear rank statistic (S is half of the simplex, not a ball), for tables outside (H), and for r × c tables (only the sizes of S, of the keys and of the lists are proved).

# What is still running or open

## Code: two places where the package is slower than the proved algorithm

The proofs found them; you asked to test both versions. (1) The tail pass for p < 1e-3 (k ≤ 4) sums each binomial tail from scratch: time grows as n instead of √n for k = 3. (2) 2 × k tables with k ≤ 3 sum the tails along the rows from scratch: O(n) instead of O(√n). An agent implements the row-to-row updates next to the current code and measures both. %@TAILS@%

## Note added after the review (6.4: threshold search vs greedy)

Added in Section 3.7. Greedy best-first listing needs a priority queue, a hash set of the outcomes seen and k(k−1) neighbours per outcome. Measured in one C++ program (k = 5, π ∝ (1,…,5), n = 300): 3.4–3.8 µs per outcome for greedy against 15 ns for our threshold search (2 passes of rows) plus one listing pass, so 20 s against 0.09 s for ε = 1e-6, and 53 s against 0.22 s for ε = 1e-10. For k = 3 the ratio is 16. Source: `experiments/bench/greedy_listing.cpp`.

## Data cases that need your decision

The readers recorded these cases as I describe; the full list is in `protocol/revision/<part>/notes.md`.

1. **Volume of single papers.** Without the cap, some papers have many tests: rank 197 (312 tests), 837 (149), 116 (131), Neurosurg (135 tables rebuilt from percentages), 368 (+108). Rates with confidence intervals count papers, so they do not change; per-test shares are now also given weighted by paper. Keep all?
2. **2-cell tests of the first field audits** (genetics, ecology, medicine): the old audits kept only tables with 3 or more cells. I added the 153 2-cell tests, because you asked for no cutoff. Keep?
3. **Family changes proposed by the readers:** rank 96 (pairwise Kruskal–Wallis, now in tables; could be rank tests); rank 865 (8 Kruskal–Wallis tests on 4 groups, not recorded: no family for k-sample rank tests).
4. **Which p to keep:** rank 81 (uncorrected vs Bonferroni), rank 688 (0.34 in the abstract, 0.97 in the results; 0.34 kept), vetagri dogbcs18-5.
5. **Paired data tested as independent** (ranks 80, 205, 304, 386, 452, 456, 486, 554): recorded as printed, as in the first protocol.
6. **Different rules between readers:** tests whose name the paper does not give: part a excluded them, parts d and new_a4 recorded them as `unspecified`. One rule should apply to all; my proposal: record them as `unspecified`.

## Still to do

%@TODO@%

