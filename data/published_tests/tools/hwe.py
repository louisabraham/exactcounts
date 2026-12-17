"""Tests of Hardy-Weinberg equilibrium (HWE) for one biallelic locus.

Counts: [n_AA, n_AB, n_BB] (the heterozygotes in the middle), N individuals, 2N alleles.

- Approximate test: Pearson X^2 with the expected counts N p^2, 2 N p q, N q^2, where p = (2 n_AA + n_AB) / (2N)
  is the allele frequency of the sample. One parameter is estimated, so the reference law is chi-square on
  1 degree of freedom (k - 1 - 1 = 1).
- Exact test (Haldane 1954): conditional on N and on the allele counts n_A, n_B, the number of heterozygotes
  has the law (Wigginton, Cutler and Abecasis 2005, equation 1)
      P(N_AB = h | N, n_A) = 2^h N! / (n_AA! h! n_BB!) * n_A! n_B! / (2N)!,
  with n_AA = (n_A - h) / 2 and n_BB = (n_B - h) / 2, for h of the parity of n_A. The probabilities are
  computed with the recurrence of their equation 2, from the most likely h, then scaled to sum to 1.
- Two-sided exact p-values: the probability ordering (P_HWE of Wigginton et al.: the outcomes not more
  probable than the observed one), and the X^2 ordering (the outcomes with X^2 at least the observed one).
  Ties: relative 1e-7.
"""
import math

from scipy import stats

TIE = 1e-7


def _alleles(counts):
    aa, ab, bb = (int(v) for v in counts)
    n = aa + ab + bb
    na, nb = 2 * aa + ab, 2 * bb + ab
    return aa, ab, bb, n, na, nb


def het_law(n, na):
    """{h: P(N_AB = h | N = n, n_A = na)} by the recurrence of Wigginton et al. (2005), scaled to sum 1."""
    nb = 2 * n - na
    rare = min(na, nb)
    # start at the most likely value: near the expected number of heterozygotes, with the parity of na
    mid = int(round(rare * (2 * n - rare) / (2 * n))) if n else 0
    if (mid - rare) % 2:
        mid += 1 if mid < rare else -1
    mid = max(rare % 2, min(mid, rare))
    w = {mid: 1.0}
    h = mid
    while h >= 2:  # downwards: P(h - 2) = P(h) h (h - 1) / (4 (n_AA + 1) (n_BB + 1))
        aa, bb = (rare - h) // 2, (2 * n - rare - h) // 2
        w[h - 2] = w[h] * h * (h - 1) / (4.0 * (aa + 1) * (bb + 1))
        h -= 2
    h = mid
    while h + 2 <= rare:  # upwards: P(h + 2) = P(h) 4 n_AA n_BB / ((h + 2) (h + 1))
        aa, bb = (rare - h) // 2, (2 * n - rare - h) // 2
        w[h + 2] = w[h] * 4.0 * aa * bb / ((h + 2.0) * (h + 1.0))
        h += 2
    s = sum(w.values())
    return {k: v / s for k, v in sorted(w.items())}


def x2(aa, ab, bb):
    """Pearson X^2 of HWE with the allele frequency of the sample."""
    n = aa + ab + bb
    na, nb = 2 * aa + ab, 2 * bb + ab
    if na == 0 or nb == 0:
        return 0.0
    return n * (4.0 * aa * bb - ab * ab) ** 2 / (na * na * nb * nb)


def g_stat(aa, ab, bb):
    """Likelihood-ratio statistic G of HWE with the allele frequency of the sample."""
    n = aa + ab + bb
    p = (2 * aa + ab) / (2 * n)
    q = 1 - p
    e = (n * p * p, 2 * n * p * q, n * q * q)
    return 2 * sum(o * math.log(o / ei) for o, ei in zip((aa, ab, bb), e) if o > 0)


def yates_stat(aa, ab, bb):
    """X^2 with Yates' continuity correction, sum (|O - E| - 1/2)^2 / E (|O - E| below 1/2 counts as 0)."""
    n = aa + ab + bb
    p = (2 * aa + ab) / (2 * n)
    q = 1 - p
    e = (n * p * p, 2 * n * p * q, n * q * q)
    return sum(max(abs(o - ei) - 0.5, 0.0) ** 2 / ei for o, ei in zip((aa, ab, bb), e) if ei > 0)


def hwe_test(counts):
    """All the p-values of HWE for counts [n_AA, n_AB, n_BB]."""
    aa, ab, bb, n, na, nb = _alleles(counts)
    out = dict(n=n, n_minor=min(na, nb))
    s = x2(aa, ab, bb)
    out["x2"] = s
    out["p_chisq_1df"] = float(stats.chi2.sf(s, 1))
    out["p_chisq_2df"] = float(stats.chi2.sf(s, 2))   # the wrong df (k - 1): not a variant, only to explain errors
    gs = g_stat(aa, ab, bb) if na and nb else 0.0
    out["g"] = gs
    out["p_g_1df"] = float(stats.chi2.sf(gs, 1))
    ys = yates_stat(aa, ab, bb) if na and nb else 0.0
    out["yates"] = ys
    out["p_yates_1df"] = float(stats.chi2.sf(ys, 1))
    if na == 0 or nb == 0:  # one allele only: one possible outcome
        out.update(p_exact_prob=1.0, p_exact_chisq=1.0, p_midp_prob=0.5, p_low=1.0, p_high=1.0)
        return out
    law = het_law(n, min(na, nb))
    p0 = law[ab]
    t0 = s
    rare = min(na, nb)
    xs = {h: x2((rare - h) // 2, h, (2 * n - rare - h) // 2) for h in law}
    out["p_exact_prob"] = min(1.0, sum(v for v in law.values() if v <= p0 * (1 + TIE)))
    out["p_midp_prob"] = min(1.0, sum(v for v in law.values() if v < p0 * (1 - TIE))
                             + 0.5 * sum(v for v in law.values() if abs(v - p0) <= TIE * p0))
    out["p_exact_chisq"] = min(1.0, sum(v for h, v in law.items() if xs[h] >= t0 * (1 - TIE) - 1e-12))
    out["p_low"] = min(1.0, sum(v for h, v in law.items() if h <= ab))   # deficit of heterozygotes
    out["p_high"] = min(1.0, sum(v for h, v in law.items() if h >= ab))  # excess of heterozygotes
    return out
