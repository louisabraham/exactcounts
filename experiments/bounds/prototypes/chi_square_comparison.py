"""Chi-square model of the bounds (exploration before the C++ code).

For the 9 tests of the dataset with p between 1e-4 and 0.8, the law of X^2 is
near chi-square with (r - 1)(c - 1) degrees of freedom. This script compares,
in that model:
  1. the Chernoff bound with the exact moment generating function,
  2. a hybrid: a degrees of freedom exact, Chernoff on the rest,
  3. a linear program on a few exponential moments (unstable: it needs
     moments with many digits; see the output).
Result: the Chernoff bound loses a factor 8 to 16 at these p; for
301-2 (p = 0.022), noparking (0.006) and the lower bounds near p = 0.13 it
does not decide. Hence the Fourier method of rxc_bounds.hpp.
Run: python3 chi_square_comparison.py
"""
import numpy as np
from scipy import stats, optimize, integrate
def chern_up(t, d):
    # min_s e^{-st} (1-2s)^{-d/2}
    if t <= d: return 1.0
    return np.exp(-(t-d)/2)*(t/d)**(d/2)
def chern_lo_tail(t, d):  # bound on P(X <= t)
    if t >= d: return 1.0
    return np.exp((d-t)/2)*(t/d)**(d/2)
for (name, p, d, side) in [("232-24",0.0019,9,'up'),("326-1",0.00303,14,'up'),("noparking",0.00592,9,'up'),("301-2",0.0222,12,'up'),("b149-40",0.000139,8,'up'),
                           ("232-14",0.799,9,'lo'),("232-26",0.354,9,'lo'),("232-16",0.135,9,'lo'),("gov",0.127,15,'lo')]:
    t = stats.chi2.isf(p, d)
    if side=='up':
        cb = chern_up(t,d)
        # hybrid: A ~ chi2_a exact, B ~ chi2_{d-a} Chernoff
        hy = {}
        for a in range(1, d):
            b = d - a
            f = lambda x: stats.chi2.pdf(x, a)*min(1.0, chern_up(t-x, b) if t-x>0 else 1.0)
            hy[a] = integrate.quad(f, 0, 200, points=[t], limit=200)[0]
        print(name, "t=%.2f p=%.4g chernoff=%.4g ratio=%.1f" % (t, p, cb, cb/p), "hybrid", {a: round(v,4) for a,v in hy.items()})
    else:
        cl = chern_lo_tail(t,d)
        hy = {}
        for a in range(1, d):
            b = d - a
            f = lambda x: stats.chi2.pdf(x, a)*max(0.0, 1 - (chern_lo_tail(t-x, b) if t-x>0 else 0.0))
            hy[a] = integrate.quad(f, 0, 200, points=[t], limit=200)[0]
        print(name, "t=%.2f p=%.4g lower=%.4g" % (t, p, 1-cl), "hybrid", {a: round(v,4) for a,v in hy.items()})


# ---- linear program on exponential moments
def mgf(s, d): return (1-2*s)**(-d/2)
def lp(t, d, S, xmax, side):
    xs = np.unique(np.concatenate([np.linspace(0, t, 600), np.linspace(t, xmax, 6000)]))
    ind = (xs >= t).astype(float) if side == 'up' else (xs < t).astype(float)
    # basis: e^{s (x - t)} / norm so that each basis has max 1 on the grid
    B = np.exp(np.outer(xs - t, S))
    nrm = B.max(axis=0)
    B = B / nrm
    cvec = np.array([np.exp(-s*t)*mgf(s,d) for s in S]) / nrm
    res = optimize.linprog(cvec, A_ub=-B, b_ub=-ind, bounds=[(None,None)]*len(S), method='highs')
    return (res.fun if res.status == 0 else None), res.message
for (name, p, d, side) in [("232-24",0.0019,9,'up'),("noparking",0.00592,9,'up'),("301-2",0.0222,12,'up'),
                           ("232-26",0.354,9,'lo'),("232-16",0.135,9,'lo'),("gov",0.127,15,'lo')]:
    t = stats.chi2.isf(p, d)
    for K in [2, 4, 6, 10, 16]:
        for (lo, hi) in [(-0.5, 0.45), (-2.0, 0.45)]:
            S = np.linspace(lo, hi, K)
            v, msg = lp(t, d, S, xmax=3*t+60, side=side)
            out = v if side == 'up' else (None if v is None else 1 - v)
            print(name, K, (lo,hi), "p=%.4g bound=%s" % (p, out), "" if v is not None else msg)
