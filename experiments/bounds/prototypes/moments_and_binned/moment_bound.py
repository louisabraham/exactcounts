"""Certified upper bound P(T >= t) <= E[q(T)] with
q(x) = (x/t)^e * prod_m ((x - a_m)/(t - a_m))^2, a_m < t rational, e in {0,1}
(q >= 0 on [0, inf), q >= 1 on [t, inf)), from exact moments of T."""
import json, sys, time
from fractions import Fraction
import numpy as np, math
from scipy.optimize import minimize
from moments import moments

def poly_coeffs(roots, e):
    # coefficients (power basis) of x^e prod (x - a)^2, as Fractions
    p = [Fraction(0)] * e + [Fraction(1)]
    for a in roots:
        for _ in range(2):
            q = [Fraction(0)] * (len(p) + 1)
            for k, ck in enumerate(p):
                q[k + 1] += ck; q[k] -= a * ck
            p = q
    return p

def bound_exact(mom, t, roots, e):
    p = poly_coeffs(roots, e)
    val = sum(ck * mom[k] for k, ck in enumerate(p))
    norm = t ** e
    for a in roots: norm *= (t - a) ** 2
    return val / norm

def best_bound(mom, t, K, inits=None):
    """Minimize E[q(T)] over the roots a_m < t (q as above), both parities e."""
    tf = float(t); best = None
    def run(e, z0):
        def f(z):
            roots = [min(Fraction(tf - math.exp(min(zz, 40.0))), t - Fraction(1, 10 ** 9)) for zz in z]
            v = bound_exact(mom, t, roots, e)
            return math.log(v) if v > 0 else 50.0
        res = minimize(f, z0, method='Nelder-Mead', options={'xatol': 1e-7, 'fatol': 1e-10, 'maxiter': 20000, 'adaptive': True})
        res = minimize(f, res.x, method='Powell', options={'xtol': 1e-8, 'ftol': 1e-12, 'maxiter': 20000})
        return res
    for e in (0, 1):
        nr = (K - e) // 2
        if nr == 0: continue
        cands = []
        # gaps d_m = t - a_m spread in (0, t) and a few beyond t (roots below 0)
        for spread in ((0.1, 0.9), (0.05, 1.2), (0.2, 2.0), (0.02, 0.7)):
            cands.append(np.log(np.linspace(spread[0], spread[1], nr) * tf))
        rs = np.random.default_rng(nr + 10 * e)
        for _ in range(4):
            cands.append(np.log(np.sort(rs.uniform(0.01, 1.5, nr)) * tf))
        bestl = None
        for z0 in cands:
            res = run(e, z0)
            if bestl is None or res.fun < bestl.fun: bestl = res
        roots = [min(Fraction(tf - math.exp(min(zz, 40.0))).limit_denominator(10 ** 6), t - Fraction(1, 10 ** 6)) for zz in bestl.x]
        b = bound_exact(mom, t, roots, e)
        if best is None or b < best[0]: best = (b, e, roots)
    return best

if __name__ == '__main__':
    R = {x['id']: x for x in json.load(open(sys.argv[1]))}
    rid = sys.argv[2]; K = int(sys.argv[3]); t0 = time.time()
    tab = R[rid]['counts']
    n = [sum(r) for r in tab]; c = [sum(x) for x in zip(*tab)]; N = sum(n)
    tobs = sum(Fraction((N * tab[i][j] - n[i] * c[j]) ** 2, N * n[i] * c[j])
               for i in range(len(n)) for j in range(len(c)))   # exact X^2
    mom = moments(tab, K); t1 = time.time()
    b, e, roots = best_bound(mom, tobs, K)
    print(json.dumps(dict(id=rid, K=K, t=float(tobs), bound=float(b), e=e, roots=[str(a) for a in roots],
                          mean=float(mom[1]), t_moments=t1 - t0, time=time.time() - t0)), flush=True)
