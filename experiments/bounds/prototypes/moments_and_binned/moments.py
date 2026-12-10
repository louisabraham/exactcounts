"""Exact moments E[T^k], k <= K, of Pearson's X^2 under the multivariate
hypergeometric law of an r x c table (fixed margins), in rational arithmetic.

Factorial moments: E[prod_ij (x_ij)_(a_ij)] = prod_i (n_i)_(A_i) prod_j (c_j)_(B_j) / (N)_(S),
A_i, B_j row and column sums of a, S total (falling factorials).
T = sum_ij (N x_ij - n_i c_j)^2 / (N n_i c_j); each (N x - m)^(2d) is expanded in
the falling-factorial basis of x (Stirling numbers of the second kind).
"""
from fractions import Fraction
from math import comb, factorial
import sys, json, time

def stirling2_table(M):
    S = [[0] * (M + 1) for _ in range(M + 1)]; S[0][0] = 1
    for e in range(1, M + 1):
        for l in range(1, e + 1):
            S[e][l] = l * S[e - 1][l] + S[e - 1][l - 1]
    return S

def ff(n, k):
    r = 1
    for i in range(k): r *= (n - i)
    return r

def moments(tab, K):
    r0, c0 = len(tab), len(tab[0])
    if r0 > c0:
        tab = [list(x) for x in zip(*tab)]
    r, c = len(tab), len(tab[0])
    n = [sum(row) for row in tab]; cs = [sum(tab[i][j] for i in range(r)) for j in range(c)]
    N = sum(n)
    S2 = stirling2_table(2 * K)
    # cell coefficients coef[(d, l)] as Fractions
    def cell_coef(m):
        out = {}
        for d in range(K + 1):
            den = factorial(d) * (N * m) ** d
            poly = [comb(2 * d, e) * N ** e * (-m) ** (2 * d - e) for e in range(2 * d + 1)]  # power basis
            for l in range(2 * d + 1):
                a = sum(poly[e] * S2[e][l] for e in range(l, 2 * d + 1))
                if a: out[(d, l)] = Fraction(a, den)
        return out
    # state: (D, A tuple) -> Fraction
    st = {(0, (0,) * r): Fraction(1)}
    for j in range(c):
        cur = {(D, A, 0): v for (D, A), v in st.items()}
        for i in range(r):
            co = cell_coef(n[i] * cs[j])
            nxt = {}
            for (D, A, B), v in cur.items():
                for (d, l), a in co.items():
                    if D + d > K: continue
                    A2 = A[:i] + (A[i] + l,) + A[i + 1:]
                    key = (D + d, A2, B + l)
                    nxt[key] = nxt.get(key, 0) + v * a
            cur = nxt
        st = {}
        for (D, A, B), v in cur.items():
            f = ff(cs[j], B)
            if f == 0: continue
            key = (D, A); st[key] = st.get(key, 0) + v * f
    mom = [Fraction(0)] * (K + 1)
    for (D, A), v in st.items():
        num = 1
        for i in range(r): num *= ff(n[i], A[i])
        if num == 0: continue
        mom[D] += v * Fraction(num, ff(N, sum(A)))
    return [m * factorial(k) for k, m in enumerate(mom)]

if __name__ == '__main__':
    R = {x['id']: x for x in json.load(open(sys.argv[1]))}
    K = int(sys.argv[3]); t0 = time.time()
    m = moments(R[sys.argv[2]]['counts'], K)
    print(json.dumps(dict(id=sys.argv[2], K=K, moments=[[x.numerator, x.denominator] for x in m],
                          approx=[float(x) for x in m], time=time.time() - t0)))
