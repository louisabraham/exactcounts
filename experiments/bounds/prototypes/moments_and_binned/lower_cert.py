"""Certified lower bounds p >= ... for 232-14 and 232-26 from exact moments (K=8 file)."""
import json, sys, time
from fractions import Fraction
import moment_lower as ml
R = {x['id']: x for x in json.load(open('rows.json'))}
out = []
for rid in ['random_pmc-232-14', 'random_pmc-232-26']:
    t0 = time.time()
    d = json.load(open('out/mom_%s_K8.json' % rid))
    mom = [Fraction(a, b) for a, b in d['moments']]
    tab = R[rid]['counts']
    n = [sum(r) for r in tab]; c = [sum(x) for x in zip(*tab)]; N = sum(n)
    t = sum(Fraction((N * tab[i][j] - n[i] * c[j]) ** 2, N * n[i] * c[j]) for i in range(len(n)) for j in range(len(c)))
    best = None
    for K in (3, 4, 5):
        for X in (100, 150, 200):
            r = ml.lower_bound(mom, t, K, X, 8)
            if r and (best is None or r['lower'] > best['lower']): best = r
    best.update(id=rid, t=float(t), time_lp=time.time() - t0, time_moments=d['time'])
    out.append(best)
    print(json.dumps({k: best[k] for k in ('id', 't', 'K', 'X', 'M', 'lower', 'main', 'eps', 'corr', 'time_lp', 'time_moments', 'b')}), flush=True)
json.dump(out, open('out/lower_cert.json', 'w'), indent=1)
