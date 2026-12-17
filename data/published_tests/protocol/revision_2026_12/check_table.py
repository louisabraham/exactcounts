#!/usr/bin/env python3
"""Recompute the usual tests of a table of counts, to compare with the printed values.
usage: python3 check_table.py '[[a, b, c], [d, e, f]]'      (a table: rows x columns)
       python3 check_table.py '[x1, x2, x3]' '[p1, p2, p3]'  (multinomial counts and null probabilities)
Prints Pearson X2, df, p; Yates (2 x 2); G; the Fisher-Freeman-Halton statistic of SPSS; exact p-values."""
import json, math, sys
import numpy as np
from scipy import stats
from scipy.special import gammaln
c = json.loads(sys.argv[1])
if isinstance(c[0], list):
    T = np.array(c); T = T[:, T.sum(0) > 0]; T = T[T.sum(1) > 0]
    chi = stats.chi2_contingency(T, correction=False)
    print(f"table {T.tolist()}  N = {T.sum()}  row totals {T.sum(1).tolist()}  column totals {T.sum(0).tolist()}")
    print(f"Pearson X2 = {chi[0]:.4f}, df = {chi[2]}, p = {chi[1]:.4g}; smallest expected count {chi[3].min():.3g}")
    g = stats.chi2_contingency(T, correction=False, lambda_="log-likelihood")
    print(f"G = {g[0]:.4f}, p = {g[1]:.4g}")
    if T.shape == (2, 2):
        y = stats.chi2_contingency(T, correction=True)
        print(f"Yates X2 = {y[0]:.4f}, p = {y[1]:.4g}; Fisher two-sided p = {stats.fisher_exact(T).pvalue:.4g}; "
              f"one-sided min p = {min(stats.fisher_exact(T, alternative=a).pvalue for a in ('less', 'greater')):.4g}")
    else:
        r, k = T.shape; N, ni, cj = T.sum(), T.sum(1), T.sum(0)
        logp = gammaln(ni + 1).sum() + gammaln(cj + 1).sum() - gammaln(N + 1) - gammaln(T + 1).sum()
        logg = ((r - 1) * (k - 1) / 2 * math.log(2 * math.pi) - (r * k - 1) / 2 * math.log(N)
                + (k - 1) / 2 * np.log(ni).sum() + (r - 1) / 2 * np.log(cj).sum())
        print(f"Fisher-Freeman-Halton statistic (SPSS) = {-2 * (logg + logp):.4f}")
        try:
            import exactcounts as ec
            print(f"exact p (Fisher-Freeman-Halton) = {ec.table_test(T.tolist(), 'prob').pvalue:.4g}; "
                  f"exact p (X2 ordering) = {ec.table_test(T.tolist(), 'chisq').pvalue:.4g}")
        except Exception as e:
            print("exact p not computed:", e)
else:
    x = np.array(c, float); p = np.array(json.loads(sys.argv[2]) if len(sys.argv) > 2 else [1] * len(c), float)
    e = p / p.sum() * x.sum(); s = stats.chisquare(x, e)
    print(f"multinomial X2 = {s.statistic:.4f}, df = {len(x) - 1}, p = {s.pvalue:.4g}")
