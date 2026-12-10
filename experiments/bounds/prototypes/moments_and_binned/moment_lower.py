"""Certified LOWER bound on P(T >= t) from exact moments E[T^k], k <= M.
For y = T/X and a polynomial p(y) = sum_{k<=K} b_k y^k with
  p <= 0 on [0, t/X),  p <= 1 on [t/X, 1]          (checked: grid + Lipschitz bound)
P(T >= t) >= E[p(y) 1(y <= 1)] + P(t <= T, y > 1) >= E[p(y)] - E[|p(y)| 1(y > 1)]
          >= sum b_k E[y^k] - (sum |b_k|) E[y^M]       (y^k <= y^M for y > 1, k <= M)."""
import json, sys, math
from fractions import Fraction
import numpy as np
from numpy.polynomial import chebyshev as C, polynomial as P
from scipy.optimize import linprog

from math import comb
def bern_coeffs(b, a, c):
    # power coefficients of p(a + (c - a) s), then Bernstein coefficients on s in [0, 1]
    n = len(b) - 1; h = c - a
    q = [Fraction(0)] * (n + 1)
    for k, bk in enumerate(b):
        # bk (a + h s)^k
        for j in range(k + 1):
            q[j] += bk * comb(k, j) * a ** (k - j) * h ** j
    return [sum(Fraction(comb(i, k), comb(n, k)) * q[k] for k in range(i + 1)) for i in range(n + 1)]

def bern_max(b, a, c, depth=0):
    beta = bern_coeffs(b, a, c)
    ub = max(beta); lb = max(beta[0], beta[-1])   # endpoint values are attained
    if ub - lb <= Fraction(1, 10 ** 9) or depth >= 40:
        return ub
    m = (a + c) / 2
    return max(bern_max(b, a, m, depth + 1), bern_max(b, m, c, depth + 1))

def lower_bound(mom, t, K, X, M=None, delta=1e-7):
    M = M or (len(mom) - 1)
    Xf = Fraction(X); yt = Fraction(t) / Xf
    mu = [m / Xf ** k for k, m in enumerate(mom)]
    muf = np.array([float(m) for m in mu[:K + 1]])
    g = np.unique(np.concatenate([np.linspace(0, 1, 20001), np.linspace(float(yt) * 0.9, min(1, float(yt) * 1.1), 4001), [float(yt)]]))
    V = C.chebvander(2 * g - 1, K)
    ub = np.where(g >= float(yt), 1.0, 0.0) - delta
    ub[np.isclose(g, float(yt))] = -delta  # p(t) <= 0 (p is continuous)
    # E[T_k(2y-1)] from power moments
    Ek = np.array([P.polyval(0, [0]) for _ in range(K + 1)], float)
    cheb_pow = [C.cheb2poly(np.eye(K + 1)[k]) for k in range(K + 1)]  # T_k(z) in powers of z
    # z = 2y - 1 -> powers of y
    def pow_in_y(cz):
        out = np.zeros(K + 1)
        for j, cj in enumerate(cz):
            out[:j + 1] += cj * P.polypow([-1, 2], j)[:j + 1]
        return out
    A = np.array([pow_in_y(cheb_pow[k]) for k in range(K + 1)])  # row k: T_k in y-powers
    obj = A @ muf
    res = linprog(-obj, A_ub=V, b_ub=ub, bounds=(None, None), method='highs')
    if not res.success: return None
    by = A.T @ res.x                      # power coefficients in y
    b = [Fraction(float(x)).limit_denominator(10 ** 12) for x in by]
    # rigorous maxima of p on [0, yt] and of p - 1 on [yt, 1] (Bernstein bounds, exact
    # rational arithmetic); eps = largest excess; p - eps is then <= indicator on [0, 1]
    e1 = bern_max(b, Fraction(0), yt)
    e2 = bern_max(b, yt, Fraction(1)) - 1
    eps = max(Fraction(0), e1, e2)
    sabs = sum(abs(bk) for bk in b) + eps
    main = sum(bk * mu[k] for k, bk in enumerate(b)) - eps
    val = main - sabs * mu[M]
    ok = True
    return dict(ok=ok, lower=float(val), lower_exact=[val.numerator, val.denominator], K=K, X=X, M=M, eps=float(eps), sabs=float(sabs),
                main=float(main), corr=float(sabs * mu[M]), b=[str(x) for x in b])

if __name__ == '__main__':
    R = {x['id']: x for x in json.load(open(sys.argv[1]))}
    d = json.load(open(sys.argv[2])); rid = d['id']
    mom = [Fraction(a, b) for a, b in d['moments']]
    tab = R[rid]['counts']
    n = [sum(r) for r in tab]; c = [sum(x) for x in zip(*tab)]; N = sum(n)
    t = sum(Fraction((N * tab[i][j] - n[i] * c[j]) ** 2, N * n[i] * c[j]) for i in range(len(n)) for j in range(len(c)))
    Mx = len(mom) - 1; best = None
    for K in range(2, Mx + 1):
        for X in [30, 40, 50, 60, 80, 100, 150]:
            if X <= float(t): continue
            r = lower_bound(mom, t, K, X, Mx)
            if r and r['ok'] and (best is None or r['lower'] > best['lower']): best = r
    print(json.dumps(dict(id=rid, t=float(t), M=Mx, best=best)))
