"""Check tools/hwe.py against full enumeration (exact fractions) and Table 1 of Wigginton et al. (2005).
Run: python3 tools/check_hwe.py"""
import itertools, os, sys
from fractions import Fraction
from math import comb
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import hwe

def enum_law(n, na):
    """Full enumeration: every placement of the na copies of A among the 2n allele positions is equally likely;
    positions 2i and 2i + 1 form individual i. Returns {h: Fraction}."""
    cnt = {}
    for pos in itertools.combinations(range(2 * n), na):
        s = set(pos)
        h = sum((2 * i in s) != (2 * i + 1 in s) for i in range(n))
        cnt[h] = cnt.get(h, 0) + 1
    tot = comb(2 * n, na)
    return {h: Fraction(c, tot) for h, c in cnt.items()}

def x2f(aa, ab, bb):
    n = aa + ab + bb; na, nb = 2 * aa + ab, 2 * bb + ab
    return Fraction(n * (4 * aa * bb - ab * ab) ** 2, na * na * nb * nb)

worst = 0.0; cases = 0
for n in range(1, 8):
    for na in range(1, 2 * n):
        law = enum_law(n, na)
        mine = hwe.het_law(n, min(na, 2 * n - na))
        assert set(law) == set(mine), (n, na, law, mine)
        for h in law:
            worst = max(worst, abs(float(law[h]) - mine[h]) / float(law[h]))
        rare = min(na, 2 * n - na)
        for h in law:  # each possible observation: exact p-values by enumeration, in fractions
            aa, bb = (rare - h) // 2, (2 * n - rare - h) // 2
            r = hwe.hwe_test([aa, h, bb])
            pprob = sum(v for v in law.values() if v <= law[h])
            t0 = x2f(aa, h, bb)
            pchi = sum(v for k, v in law.items() if x2f((rare - k) // 2, k, (2 * n - rare - k) // 2) >= t0)
            pmid = sum(v for v in law.values() if v < law[h]) + Fraction(1, 2) * sum(v for v in law.values() if v == law[h])
            for a, b in ((r["p_exact_prob"], pprob), (r["p_exact_chisq"], pchi), (r["p_midp_prob"], pmid)):
                worst = max(worst, abs(a - float(b)) / float(b))
            cases += 1
print(f"full enumeration: N = 1..7, every allele count and every outcome ({cases} cases): largest relative error {worst:.2e}")

# Table 1 of Wigginton et al. (2005): N = 100 individuals, 21 copies of the minor allele
law = hwe.het_law(100, 21)
tab_prob = {7: 0.000001, 9: 0.000047, 11: 0.000870, 13: 0.009375, 15: 0.059283, 17: 0.214465, 19: 0.406355, 21: 0.309604}
tab_phwe = {9: 0.000048, 11: 0.000919, 13: 0.010293, 15: 0.069576, 17: 0.284042, 19: 1.000000, 21: 0.593645}
assert law[5] < 1e-6
for h, v in tab_prob.items():
    assert abs(law[h] - v) <= 6e-7, (h, law[h], v)
for h, v in tab_phwe.items():
    r = hwe.hwe_test([(21 - h) // 2, h, (200 - 21 - h) // 2])
    assert abs(r["p_exact_prob"] - v) <= 6e-7, (h, r["p_exact_prob"], v)
print("Table 1 of Wigginton et al. (2005): the probabilities and P_HWE agree to 6 decimals")
# X^2: the same as Pearson's statistic with the expected counts of the sample allele frequency (scipy)
import numpy as np
from scipy import stats
rng = np.random.default_rng(1)
for _ in range(2000):
    c = rng.integers(0, 60, 3)
    if (2 * c[0] + c[1]) == 0 or (2 * c[2] + c[1]) == 0:
        continue
    n = c.sum(); p = (2 * c[0] + c[1]) / (2 * n)
    e = n * np.array([p * p, 2 * p * (1 - p), (1 - p) ** 2])
    ref = stats.chisquare(c, e).statistic
    assert abs(hwe.x2(*map(int, c)) - ref) <= 1e-9 * max(1, ref)
print("X^2 agrees with scipy.stats.chisquare (expected counts from the sample allele frequency) on 2000 random tables")
