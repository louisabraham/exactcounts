#!/usr/bin/env python3
"""The join between two columns against the join inside the middle column (paper/methods.tex, Section 3.3).

Count mode (the masses count partial tables; the program makes and keeps the same entries), radix sort,
probability statistic (and G, X^2 for the first series), one run at a time with no other program running.
Tables: fixed margins (equal row totals, column totals proportional to 1, 1 + 1/c, ...), drawn with
seed [r, c, N, 3]; a table is kept when 2 (sum log x! - sum lgamma(E + 1)) is within 3 % of the chi2
quantile at 0.6 (p near 0.4). 8 tables for each N of the first series, the first 4 for the larger N.

usage: python3 run.py small   # 5x5 N = 80..280 (prob), 120/200/280 (G, X^2); 4x5 N = 128/256/512 (all)
       python3 run.py large   # 5x5 N = 320/360/400, 4x5 N = 640/768 (prob, 4 tables, up to 80 GB)
"""
import json, os, subprocess, sys, re
import numpy as np
from scipy.stats import chi2, random_table
from scipy.special import gammaln

HERE = os.path.dirname(os.path.abspath(__file__))
BIN = os.path.join(HERE, 'driver')


def margins(r, c, N):
    n = np.full(r, N // r)
    w = 1 + np.arange(c) / c; x = N * w / w.sum(); d = np.floor(x).astype(int)
    d[np.argsort(-(x - d))[:N - d.sum()]] += 1
    return n, d[::-1].copy()


def tables(r, c, N):
    df = (r - 1) * (c - 1); q = chi2.isf(0.4, df); lo, hi = 0.97 * q, 1.03 * q
    n, d = margins(r, c, N); E = np.outer(n, d) / N; TE = gammaln(E + 1).sum()
    rt = random_table(n, d, seed=np.random.default_rng([r, c, N, 3]))
    out = []
    for _ in range(200000):
        tb = rt.rvs().astype(int)
        if lo <= 2 * (gammaln(tb + 1).sum() - TE) <= hi:
            out.append(tb.tolist())
            if len(out) == 8:
                break
    return out


def plan(series):
    if series == 'small':
        p = [((5, N), 'prob', 8) for N in (80, 120, 160, 200, 240, 280)]
        p += [((5, N), s, 8) for s in ('llr', 'chisq') for N in (120, 200, 280)]
        p += [((4, N), s, 8) for s in ('prob', 'llr', 'chisq') for N in (128, 256, 512)]
        return p
    return [((5, N), 'prob', 4) for N in (320, 360, 400)] + [((4, N), 'prob', 4) for N in (640, 768)]


def main():
    out = open(os.path.join(HERE, 'results', 'runs.jsonl'), 'a')
    env = dict(os.environ, COUNT_MODE='1', RADIX='1')
    for (r, N), stat, ntab in plan(sys.argv[1]):
        for k, tb in enumerate(tables(r, 5, N)[:ntab]):
            inp = f"{r} 5\n" + "\n".join(" ".join(map(str, x)) for x in tb)
            # join between two columns (no cut), or inside the middle column (bit 2 of the cut mask: column 3)
            for v, j, m in (('between', '-1', '-1'), ('inside', '3', '4')):
                o = subprocess.run(['/usr/bin/time', '-l', BIN, stat, '0', '-', '600', j, m, '0', '0', '0'],
                                   input=inp, capture_output=True, text=True, env=env)
                x = json.loads(o.stdout)
                rss = int(re.search(r'(\d+)\s+maximum resident set size', o.stderr).group(1))
                out.write(json.dumps(dict(r=r, c=5, N=N, k=k, stat=stat, v=v, status=x['status'], t=x['t'],
                                          tdisc=x['tdisc'], p=x['p'], prof=x['prof'], steps=x['steps'],
                                          disc=x['disc'], rss=rss)) + "\n")
                out.flush()
        print(r, N, stat, 'done', flush=True)


if __name__ == '__main__':
    main()
