"""Dynamic programs for ordered categories and boxes (exact, or certified bounds).

ks1_pvalue   one-sample discrete Kolmogorov-Smirnov, P(D >= d), X ~ Mult(n, p)
cvm1_bounds  one-sample discrete Cramer-von Mises W^2: certified [lo, hi] for P(W2 >= w)
ks2_pvalue   two-sample discrete KS, conditional on the pooled counts (permutation law)
box_mult     P(X_i <= b_i for all i), X ~ Mult(n, p)
box_hyper    P(X_i <= b_i for all i), X ~ multivariate hypergeometric(K, n)
"""
import numpy as np
from scipy import stats
from scipy.special import gammaln

RTOL = 1e-9   # outcomes with T >= t (1 - RTOL) count as at least as extreme


def ks_stat(X, p):
    """D = max_c |S_c - n P_c| / n for X of shape (..., k)."""
    X = np.asarray(X)
    n = X.sum(-1, keepdims=True)
    S = np.cumsum(X, -1)[..., :-1]
    return np.abs(S - n * np.cumsum(p)[:-1]).max(-1) / n[..., 0]


def cvm_stat(X, p):
    """W^2 = n^-1 sum_j Z_j^2 p_j, Z_j = S_j - n P_j (Choulakian et al. 1994)."""
    X = np.asarray(X)
    n = X.sum(-1, keepdims=True)
    Z = np.cumsum(X, -1) - n * np.cumsum(p)
    return (Z ** 2 * p).sum(-1) / n[..., 0]


def _binom_matrix(src, dst, m_left, r):
    """M[a, b] = P(Bin(m_left[a], r) = dst[b] - src[a])."""
    return stats.binom.pmf(dst[None, :] - src[:, None], m_left[:, None], r)


def ks1_pvalue(d, p, n):
    """Exact P(D >= d). Markov chain over S_c; states outside the band removed."""
    p = np.asarray(p, float)
    k = len(p)
    P = np.cumsum(p)
    lim = d * n * (1 - RTOL)          # kept: |S_c - n P_c| < lim
    s = np.arange(n + 1)
    v = np.zeros(n + 1)
    v[0] = 1.0
    rem = 1.0
    for c in range(k - 1):
        r = min(1.0, p[c] / rem)
        rem -= p[c]
        lo = max(int(np.floor(n * P[c] - lim)) + 1, 0)
        hi = min(int(np.ceil(n * P[c] + lim)) - 1, n)
        src = np.nonzero(v > 0)[0]
        new = np.zeros(n + 1)
        if lo <= hi and len(src):
            J = s[lo:hi + 1]
            new[lo:hi + 1] = v[src] @ _binom_matrix(src, J, n - src, r)
        v = new
    return max(0.0, 1.0 - v.sum())


def cvm1_bounds(w, p, n, G=2000, drop=1e-18, weights=None):
    """Certified bounds lo <= P(W2 >= w) <= hi.

    State (S_c, g): g = sum of the terms t_c = p_c Z_c^2 / n rounded down
    (resp. up) to a grid of step h = w / G.  Rounded down, sum >= G implies
    W2 >= w; rounded up, W2 >= w implies sum >= G.
    `weights` (default p) gives any statistic sum_c a_c Z_c^2 / n, c < k: CvM with the
    weights t_c = (p_c + p_{c+1}) / 2 of Choulakian et al. (1994), or Anderson-Darling
    with a_c = t_c / (P_c (1 - P_c)).  States with probability
    below `drop` are removed and their mass is added to hi.
    """
    p = np.asarray(p, float)
    k = len(p)
    P = np.cumsum(p)
    wgt = p if weights is None else np.asarray(weights, float)   # term c: wgt_c Z_c^2 / n
    wt = w * (1 - RTOL)
    h = wt / G
    out = []
    for rnd in (np.floor, np.ceil):
        V = np.zeros((1, G))       # rows: states S in `src`
        V[0, 0] = 1.0
        src = np.array([0])
        ext = 0.0                  # mass already with sum >= G
        lost = 0.0
        rem = 1.0
        for c in range(k - 1):
            r = min(1.0, p[c] / rem)
            rem -= p[c]
            J = np.arange(src.min(), n + 1)
            M = _binom_matrix(src, J, n - src, r)          # (src, J)
            U = M.T @ V                                     # (J, G)
            q = rnd(wgt[c] * (J - n * P[c]) ** 2 / n / h).astype(np.int64)
            new = np.zeros_like(U)
            for a in range(len(J)):
                qa = q[a]
                if qa >= G:
                    ext += U[a].sum()
                elif qa > 0:
                    new[a, qa:] = U[a, :G - qa]
                    ext += U[a, G - qa:].sum()
                else:
                    new[a] = U[a]
            mass = new.sum(1)
            keep = mass > drop
            lost += mass[~keep].sum()
            src, V = J[keep], new[keep]
        out.append((ext, lost))
    lo = out[0][0]
    hi = out[1][0] + out[1][1]
    return lo, min(1.0, hi)


def cls_weights(p, stat="cvm", w="t"):
    """Per-cell weights a_c of the statistics of Choulakian, Lockhart and Stephens (1994)."""
    p = np.asarray(p, float) / np.sum(p)
    t = (p + np.roll(p, -1)) / 2 if w == "t" else p
    if stat == "cvm":
        return t
    P = np.cumsum(p)
    a = np.zeros_like(p)
    a[:-1] = t[:-1] / (P[:-1] * (1 - P[:-1]))
    return a


def quad_stat(X, p, a):
    """sum_c a_c Z_c^2 / n, Z_c = S_c - n P_c."""
    X = np.asarray(X)
    n = X.sum(-1, keepdims=True)
    Z = np.cumsum(X, -1) - n * np.cumsum(p)
    return (Z ** 2 * a).sum(-1) / n[..., 0]


def cvm2_bounds(x, y, G=2000, drop=1e-18):
    """Two-sample CvM with ties, W2 = n1 n2 / N^2 sum_c t_c (F1_c - F2_c)^2 with t_c the pooled
    count of level c: certified [lo, hi] for P(W2 >= w_obs | pooled counts) (permutation law,
    chain over s = S1_c as ks2_pvalue, sum of terms on a grid as cvm1_bounds)."""
    x, y = np.asarray(x), np.asarray(y)
    cnt = x + y
    n1, n2 = int(x.sum()), int(y.sum())
    N = n1 + n2
    k = len(cnt)
    coef = n1 * n2 / N ** 2

    def term(s, C, c):
        return coef * cnt[c] * (s / n1 - (C - s) / n2) ** 2

    S1 = np.cumsum(x); Cs = np.cumsum(cnt)
    w = sum(term(S1[c], Cs[c], c) for c in range(k))
    wt = w * (1 - RTOL)
    h = wt / G
    out = []
    for rnd in (np.floor, np.ceil):
        V = np.zeros((1, G)); V[0, 0] = 1.0
        src = np.array([0]); ext = 0.0; lost = 0.0
        left = N; C = 0
        for c in range(k - 1):
            cc = int(cnt[c])
            j = np.arange(cc + 1)
            S, Jm = src[:, None], j[None, :]
            dr = n1 - S
            ok = (Jm <= dr) & (dr - Jm <= left - cc)
            lp = np.where(ok, _lchoose(cc, Jm) + _lchoose(left - cc, np.where(ok, dr - Jm, 0))
                          - _lchoose(left, dr), -np.inf)
            dst = np.arange(src.min(), min(n1, src.max() + cc) + 1)
            M = np.zeros((len(src), len(dst)))
            rows, cols = np.nonzero(ok)
            M[rows, (S + Jm)[rows, cols] - dst[0]] = np.exp(lp[rows, cols])
            U = M.T @ V
            C += cc; left -= cc
            q = rnd(term(dst, C, c) / h).astype(np.int64)
            new = np.zeros_like(U)
            for a_ in range(len(dst)):
                qa = q[a_]
                if qa >= G:
                    ext += U[a_].sum()
                elif qa > 0:
                    new[a_, qa:] = U[a_, :G - qa]; ext += U[a_, G - qa:].sum()
                else:
                    new[a_] = U[a_]
            mass = new.sum(1); keep = mass > drop
            lost += mass[~keep].sum()
            src, V = dst[keep], new[keep]
        out.append((ext, lost))
    return w, out[0][0], min(1.0, out[1][0] + out[1][1])


def ks2_stat(x, y):
    """D = max_c |S1_c / n1 - S2_c / n2|."""
    x, y = np.asarray(x), np.asarray(y)
    return np.abs(np.cumsum(x) / x.sum() - np.cumsum(y) / y.sum()).max()


def _lchoose(a, b):
    return gammaln(a + 1) - gammaln(b + 1) - gammaln(a - b + 1)


def ks2_pvalue(x, y):
    """Exact P(D >= d_obs | pooled counts c = x + y): x is multivariate
    hypergeometric.  Chain over s = S1_c with
    x_c | s ~ Hypergeom(N - C_{c-1} items, c_c of type c, n1 - s draws)."""
    x, y = np.asarray(x), np.asarray(y)
    cnt = x + y
    n1, n2 = int(x.sum()), int(y.sum())
    N = n1 + n2
    k = len(cnt)
    d = ks2_stat(x, y) * (1 - RTOL)
    v = np.zeros(n1 + 1)
    v[0] = 1.0
    left = N
    C = 0
    s = np.arange(n1 + 1)
    for c in range(k - 1):
        cc = int(cnt[c])
        new = np.zeros(n1 + 1)
        src = np.nonzero(v > 0)[0]
        j = np.arange(cc + 1)
        # x_c = j given s: choose(cc, j) choose(left - cc, n1 - s - j) / choose(left, n1 - s)
        S, Jm = src[:, None], j[None, :]
        dr = n1 - S
        ok = (Jm <= dr) & (dr - Jm <= left - cc)
        lp = np.where(ok, _lchoose(cc, Jm) + _lchoose(left - cc, np.where(ok, dr - Jm, 0))
                      - _lchoose(left, dr), -np.inf)
        W = v[src, None] * np.exp(lp)
        np.add.at(new, (S + Jm)[ok], W[ok])
        C += cc
        left -= cc
        # remove paths with |s/n1 - (C - s)/n2| >= d
        bad = np.abs(s / n1 - (C - s) / n2) >= d
        new[bad] = 0.0
        v = new
    return max(0.0, 1.0 - v.sum())


def _trunc_conv(pmfs, n):
    """Coefficient n of the product of the polynomials in pmfs.
    Entries that are exactly 0 (underflow) at both ends are cut: an offset
    keeps the degree."""
    acc, off = np.array([1.0]), 0
    for f in pmfs:
        nz = np.nonzero(f)[0]
        if len(nz) == 0:
            return 0.0
        acc = np.convolve(acc, f[nz[0]:nz[-1] + 1])
        off += nz[0]
        acc = acc[:max(0, n - off + 1)]
        if len(acc) == 0:
            return 0.0
    return acc[n - off] if 0 <= n - off < len(acc) else 0.0


def box_mult(b, p, n):
    """Levin (1981): Y_i ~ Poisson(n p_i) independent,
    P(X <= b) = P(Y_i <= b_i for all i, sum Y = n) / P(sum Y = n)."""
    b = np.minimum(np.asarray(b), n)
    pm = [stats.poisson.pmf(np.arange(bi + 1), n * pi) for bi, pi in zip(b, p)]
    return _trunc_conv(pm, n) / stats.poisson.pmf(n, n)


def box_hyper(b, K, n):
    """Same with Y_i ~ Bin(K_i, n / N): sum Y ~ Bin(N, n / N), and given
    sum Y = n, Y is multivariate hypergeometric(K, n)."""
    K = np.asarray(K)
    N = int(K.sum())
    q = n / N
    b = np.minimum(np.minimum(np.asarray(b), K), n)
    pm = [stats.binom.pmf(np.arange(bi + 1), Ki, q) for bi, Ki in zip(b, K)]
    return _trunc_conv(pm, n) / stats.binom.pmf(n, N, q)


def watson_stat(X, p):
    """Watson U^2 of Choulakian et al. (1994): (B - A^2) / n with A = sum t_j Z_j, B = sum t_j Z_j^2,
    t_j = (p_j + p_{j+1}) / 2 (cyclic), Z_j = S_j - n P_j."""
    X = np.asarray(X)
    p = np.asarray(p, float) / np.sum(p)
    t = (p + np.roll(p, -1)) / 2
    n = X.sum(-1, keepdims=True)
    Z = np.cumsum(X, -1) - n * np.cumsum(p)
    A = (t * Z).sum(-1)
    return ((t * Z ** 2).sum(-1) - A ** 2) / n[..., 0]


def _lattice_scale(t, maxlam=2000):
    """Smallest integer lam <= maxlam with lam * t_c an integer for all c, or None."""
    for lam in range(1, maxlam + 1):
        v = lam * np.asarray(t)
        if np.all(np.abs(v - np.rint(v)) < 1e-9):
            return lam
    return None


def watson1_bounds(u, p, n, cells=1e8, drop=1e-18, nsd=6.0):
    """Certified bounds lo <= P(U^2 >= u) <= hi, X ~ Mult(n, p).

    U^2 = (B - A^2) / n is not a sum of one term per cell, so the state of the chain is
    (S_c, A_c, B_c), with A_c = sum_{j<=c} t_j Z_j and B_c = sum_{j<=c} t_j Z_j^2.
    A: when lam * t_j is an integer for all j (for example a uniform null,
    lam = k), A moves on the exact lattice of step 1 / lam (no error);
    otherwise it is rounded to the nearest point of a grid of step hA.
    B is rounded to the nearest point of a grid of step hB.  After m terms the
    error is at most m h / 2.  At the end a state is surely extreme if
    B - A^2 >= n u for all (A, B) in its error box, surely not extreme if
    B - A^2 < n u for all of them, and uncertain otherwise (mass added to hi).
    A is kept in [-Ac, Ac] (nsd standard deviations of the partial sums); B above
    Bc = n u + (5 sd(A))^2 goes to an overflow cell per (S, A).  Mass removed
    (A out of range, states below `drop`) is added to hi.
    """
    p = np.asarray(p, float) / np.sum(p)
    k = len(p)
    P = np.cumsum(p)
    t = (p + np.roll(p, -1)) / 2
    v = n * u * (1 - RTOL)
    sd = 0.0
    for c in range(k - 1):
        T = np.array([t[i:c + 1].sum() for i in range(k)])
        sd = max(sd, np.sqrt(max(n * (p @ T ** 2 - (p @ T) ** 2), 0.0)))
    T = np.array([t[i:k - 1].sum() for i in range(k)])
    sd_fin = np.sqrt(max(n * (p @ T ** 2 - (p @ T) ** 2), 0.0))
    Ac = max(nsd * sd, 1.0)
    Bc = v + (5 * sd_fin) ** 2 + 1.0
    srange = min(n + 1, int(2 * nsd * np.sqrt(n / 4) + 3))
    per = cells / srange
    lam = _lattice_scale(t[:k - 1])
    if lam is not None and 2 * Ac * lam + 3 <= per / 200:
        hA = 1.0 / lam
        GA = int(np.ceil(2 * Ac * lam)) + 3
        exact_A = True
    else:
        GA = max(50, int(np.sqrt(per / 2)))
        hA = 2 * Ac / GA
        exact_A = False
    GB = max(100, int(per / GA))
    hB = Bc / GB
    # A index g <-> A value (g + base) hA + off; off = sum of the constant parts (exact mode), 0 otherwise
    off = 0.0
    base = int(np.floor(-Ac / hA))
    V = np.zeros((1, GA, GB + 1))      # last B cell: overflow
    V[0, -base, 0] = 1.0
    src = np.array([0])
    lost = 0.0
    rem = 1.0
    m = 0
    for c in range(k - 1):
        r = min(1.0, p[c] / rem)
        rem -= p[c]
        J = np.arange(src.min(), n + 1)
        M = _binom_matrix(src, J, n - src, r)
        U = (M.T @ V.reshape(len(src), -1)).reshape(len(J), GA, GB + 1)
        Z = J - n * P[c]
        if exact_A:
            off_new = off - t[c] * n * P[c]
            base_new = int(np.floor((-Ac - off_new) / hA))
            qa = np.rint(lam * t[c] * J).astype(np.int64) - (base_new - base)
            off, base = off_new, base_new
        else:
            qa = np.rint(t[c] * Z / hA).astype(np.int64)
            m += 0
        qb = np.rint(t[c] * Z ** 2 / hB).astype(np.int64)
        m += 1
        new = np.zeros_like(U)
        for i in range(len(J)):
            R = U[i]
            a, b = qa[i], qb[i]
            if abs(a) >= GA:
                lost += R.sum()
                continue
            if a > 0:
                lost += R[GA - a:].sum(); R2 = np.zeros_like(R); R2[a:] = R[:GA - a]
            elif a < 0:
                lost += R[:-a].sum(); R2 = np.zeros_like(R); R2[:GA + a] = R[-a:]
            else:
                R2 = R
            out = new[i]
            out[:, GB] += R2[:, GB]
            if b >= GB:
                out[:, GB] += R2[:, :GB].sum(1)
            elif b > 0:
                out[:, b:GB] += R2[:, :GB - b]
                out[:, GB] += R2[:, GB - b:GB].sum(1)
            else:
                out[:, :GB] += R2[:, :GB]
        mass = new.sum((1, 2))
        keep = mass > drop
        lost += mass[~keep].sum()
        src, V = J[keep], new[keep]
    eA = 0.0 if exact_A else m * hA / 2
    eB = m * hB / 2
    Ag = (np.arange(GA) + base) * hA + off
    Alo, Ahi = Ag - eA, Ag + eA
    A2max = np.maximum(Alo ** 2, Ahi ** 2)
    A2min = np.where((Alo <= 0) & (Ahi >= 0), 0.0, np.minimum(Alo ** 2, Ahi ** 2))
    Bg = np.arange(GB) * hB
    W = V.sum(0)
    sure = (Bg[None, :] - eB - A2max[:, None]) >= v
    never = (Bg[None, :] + eB - A2min[:, None]) < v
    lo = W[:, :GB][sure].sum()
    unc = W[:, :GB][~sure & ~never].sum()
    ov_sure = (Bc - eB - A2max) >= v
    lo += W[ov_sure, GB].sum()
    unc += W[~ov_sure, GB].sum()
    return lo, min(1.0, lo + unc + lost)
