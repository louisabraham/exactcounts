"""First prototype of the Chernoff bound with Hoelder's (Young's) inequality.

Superseded by core/exactcounts/rxc_bounds.hpp (holder_log, holder_chernoff),
which adds the windows of the hypergeometric law of each cell (needed for
s > 0: without them the per-cell sequences have a second mode at their cap,
see the comments of the README) and the rounding bounds. Kept for reference:
it shows the structure (1-D convolutions per row, closed form of W0, the
Hoelder exponents q_u = 1 - kappa / T_u).
Run: python3 holder_chernoff.py [id parts]   (reads the dataset JSON)
"""
import json, math, sys
import numpy as np
from scipy import stats, special, optimize

def lfact(n): return special.gammaln(np.asarray(n, float) + 1)

def logconv_at(seqs, target):
    """seqs: list of (offset, logvalues). Returns log of (conv of exp(seqs))(target)."""
    off = 0; acc = np.array([1.0]); lacc = 0.0
    for (o, lv) in seqs:
        m = lv.max(); v = np.exp(lv - m)
        acc = np.convolve(acc, v); lacc += m; off += o
        mm = acc.max(); acc /= mm; lacc += math.log(mm)
    i = target - off
    if i < 0 or i >= len(acc) or acc[i] <= 0: return -np.inf
    return lacc + math.log(acc[i])

def cell_logw(T_u, C_k, N, beta, s, trunc=80.0):
    cap = min(T_u, C_k)
    e = T_u * C_k / N
    x = np.arange(cap + 1)
    lw = x * beta + s * (x - e) ** 2 / e - lfact(x)
    m = lw.max()
    keep = np.nonzero(lw >= m - trunc)[0]
    lo, hi = keep[0], keep[-1]
    return lo, lw[lo:hi + 1]

def a2_logF(T, C, s, ab, ps):
    alpha, beta = ab
    N = sum(T)
    # log W0
    lW0 = float(np.dot(beta, C)) + float(np.dot(alpha, T)) + lfact(N) - lfact(T).sum() - lfact(C).sum()
    tot = 0.0
    for u, Tu in enumerate(T):
        p = ps[u]
        seqs = [cell_logw(Tu, Ck, N, alpha[u] + beta[k], s) for k, Ck in enumerate(C)]
        seqs = [(o, p * lv) for (o, lv) in seqs]
        tot += logconv_at(seqs, Tu) / p
    return tot - lW0

def saddle_beta(T, C, s, iters=60):
    # IPF on the tilted product law: E[x_uk] under weights exp(x(alpha_u+beta_k) + s g - log x!)
    N = sum(T); U = len(T); K = len(C)
    alpha = np.zeros(U); beta = np.zeros(K)
    for it in range(iters):
        Ex = np.zeros((U, K))
        for u in range(U):
            for k in range(K):
                cap = min(T[u], C[k]); e = T[u] * C[k] / N
                x = np.arange(cap + 1)
                lw = x * (alpha[u] + beta[k]) + s * (x - e) ** 2 / e - lfact(x)
                w = np.exp(lw - lw.max()); Ex[u, k] = (x * w).sum() / w.sum()
        # update alpha and beta by log ratio (approx)
        alpha += 0.7 * np.log(np.array(T) / Ex.sum(1))
        Ex2 = Ex * np.exp(0.0)
        beta += 0.7 * np.log(np.array(C) / Ex.sum(0))
    return alpha, beta

def holder_ps(T):
    # optimal q_u = 1 - kappa/T_u on the largest units with q > 0
    order = np.argsort(T)[::-1]
    best = None
    for k in range(2, len(T) + 1):
        sel = order[:k]
        kappa = (k - 1) / sum(1.0 / T[i] for i in sel)
        if kappa >= min(T[i] for i in sel): break
        best = (sel, kappa)
    ps = [1.0] * len(T)
    sel, kappa = best
    for i in sel:
        q = 1 - kappa / T[i]
        ps[i] = 1.0 / (1 - q)
    return ps

def bounds(Tab, lim, mode='holder'):
    Tab = np.array(Tab)
    res = {}
    for orient in (0, 1):
        A = Tab if orient == 0 else Tab.T
        T = A.sum(1); C = A.sum(0)
        ps = holder_ps(T) if mode == 'holder' else None
        def up(s):
            beta = saddle_beta(T, C, s, iters=30)
            return a2_logF(T, C, s, beta, ps) - s * lim
        def lo(s):  # s>0: log bound of P(X < lim) = s lim + log F(-s)
            beta = saddle_beta(T, C, -s, iters=30)
            return a2_logF(T, C, -s, beta, ps) + s * lim
        r1 = optimize.minimize_scalar(up, bounds=(1e-4, 0.49), method='bounded', options={'xatol': 1e-3})
        r2 = optimize.minimize_scalar(lo, bounds=(1e-4, 3.0), method='bounded', options={'xatol': 1e-3})
        res[orient] = (r1.fun, r1.x, r2.fun, r2.x)
    return res

if __name__ == '__main__':
    import os
    d = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..', 'data', 'published_tests', 'published_tests.json')))
    W = [r for r in d['rows'] if r.get('counts') is not None]
    stop = [r for r in W if (r.get('exact_status') or '') not in ('ok', 'out of scope', '')]
    und = [r for r in stop if r.get('decision_exact') is None and r['test_family'] == 'contingency_rxc']
    sel = sys.argv[1:] 
    for r in und:
        if sel and not any(s in r['id'] for s in sel): continue
        T = np.array(r['counts']); T = T[:, T.sum(0) > 0]; T = T[T.sum(1) > 0]
        c = stats.chi2_contingency(T, correction=False)
        X2 = c[0]; lim = X2 - 1e-8 * max(X2, 1)
        b = bounds(T, lim)
        up = min(b[0][0], b[1][0]); lo = min(b[0][2], b[1][2])
        print("%-28s %s N=%d approx=%.3g  upper=%.3g (orient %s, s=%.3f/%.3f)  lowerP=%.4g" % (
            r['id'], T.shape, T.sum(), c[1], math.exp(min(0, up)), 0 if b[0][0] <= b[1][0] else 1, b[0][1], b[1][1], 1 - math.exp(min(0, lo))), flush=True)
