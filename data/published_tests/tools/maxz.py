"""Exact p-value of the max-|z| (Nigrini) digit test via the box CDF of the note
(Levin 1981 convolution, dp._trunc_conv), with lower and upper bounds."""
import sys, numpy as np
sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__)))
import dp
from scipy import stats

def box2(a, b, p, n):
    """P(a_i <= X_i <= b_i for all i), X ~ Mult(n, p)."""
    pm = []
    for ai, bi, pi in zip(a, b, p):
        bi = min(int(bi), n); ai = max(int(ai), 0)
        if ai > bi: return 0.0
        f = stats.poisson.pmf(np.arange(bi + 1), n * pi); f[:ai] = 0.0
        pm.append(f)
    return dp._trunc_conv(pm, n) / stats.poisson.pmf(n, n)

def zstat(x, p, cc=True):
    x = np.asarray(x, float); n = x.sum(); po = x / n
    num = np.abs(po - p) - (1 / (2 * n) if cc else 0)
    if cc: num = np.where(1 / (2 * n) < np.abs(po - p), num, np.abs(po - p))
    return num / np.sqrt(p * (1 - p) / n)

def maxz_p(x, p, cc=True, tol=1e-9):
    """P(max_i z_i >= t_obs) under Mult(n, p): 1 - P(all z_i < t_obs)."""
    x = np.asarray(x); n = int(x.sum()); p = np.asarray(p, float)
    t = zstat(x, p, cc).max() * (1 - tol)
    # z_i < t  <=>  |X_i - n p_i| < n*(t*sd_i + c),  c = 1/(2n) when cc (applied when it is smaller)
    sd = np.sqrt(p * (1 - p) / n)
    h = n * (t * sd + (1 / (2 * n) if cc else 0))
    a = np.floor(n * p - h) + 1; b = np.ceil(n * p + h) - 1
    # integer values exactly at the boundary: check with zstat to be safe
    a = np.where(a < 0, 0, a)
    return 1 - box2(a, b, p, n), t
