import numpy as np, exactcounts, subprocess, json, sys, os
rng = np.random.default_rng(int(sys.argv[1]) if len(sys.argv) > 1 else 5)
bad = 0
for trial in range(10):
    r, c = int(rng.integers(3, 5)), int(rng.integers(3, 5))
    P = rng.dirichlet(np.ones(r * c) * 3).reshape(r, c)
    tab = rng.multinomial(int(rng.integers(40, 110)), P.ravel()).reshape(r, c)
    if (tab.sum(0) == 0).any() or (tab.sum(1) == 0).any(): continue
    ex = exactcounts.table_test(tab.tolist(), stat='chisq', threads=8).pvalue
    res = {}
    for mode in ('upper', 'lower'):
        args = ['binned/binmitm', mode, os.environ.get('DELTA','0.02'), os.environ.get('ZZ','9'), str(max(1, min(r, c) and (max(r, c)) // 2)), '4', str(r), str(c)] + [str(v) for v in tab.ravel()]
        out = subprocess.run(args, capture_output=True, text=True).stdout
        res[mode] = json.loads(out)['bound']
    ok = res['lower'] <= ex * (1 + 1e-12) and ex <= res['upper'] * (1 + 1e-12)
    bad += not ok
    print(r, c, tab.sum(), 'lower %.6g exact %.6g upper %.6g' % (res['lower'], ex, res['upper']), ok)
print('violations', bad)
