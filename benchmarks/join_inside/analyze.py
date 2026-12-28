#!/usr/bin/env python3
"""Summary of results/runs.jsonl for paper/scripts/join_inside.py: results/summary.json.

For each shape, statistic and N: means over the tables of the time of a run, of the entries made and kept
(all the steps), of the states of the join stage, and their ratios (inside / between)."""
import json, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
rows = [json.loads(l) for l in open(os.path.join(HERE, 'results', 'runs.jsonl'))]
rows = [d for d in rows if d.get('status') == 'ok']
JOIN_STAGE = {'between': 2, 'inside': 3}  # index of the join stage in 'disc'
out = {}
for key in sorted({(d['r'], d['stat'], d['N']) for d in rows}):
    r, stat, N = key
    ent = {}
    for v in ('between', 'inside'):
        D = [d for d in rows if (d['r'], d['stat'], d['N'], d['v']) == key + (v,)]
        ent[v] = dict(n=len(D), t=float(np.mean([d['t'] for d in D])),
                      made=float(np.mean([sum(s[3] for s in d['steps']) for d in D])),
                      kept=float(np.mean([sum(s[2] for s in d['steps']) for d in D])),
                      states=float(np.mean([d['disc'][JOIN_STAGE[v]][0] for d in D])),
                      rss_gb=(float(np.mean([d['rss'] for d in D if 'rss' in d])) / 1e9) if any('rss' in d for d in D) else None)  # peak memory: larger N only
    b, i = ent['between'], ent['inside']
    out[f"{r}x5 {stat} {N}"] = dict(r=r, c=5, stat=stat, N=N, tables=min(b['n'], i['n']), between=b, inside=i,
                                    time_ratio=i['t'] / b['t'], made_ratio=i['made'] / b['made'],
                                    kept_ratio=i['kept'] / b['kept'], states_ratio=i['states'] / b['states'],
                                    made_per_kept_between=b['made'] / b['kept'], made_per_kept_inside=i['made'] / i['kept'])
json.dump(out, open(os.path.join(HERE, 'results', 'summary.json'), 'w'), indent=1)
for k, s in out.items():
    print(f"{k:16s} tables {s['tables']} time ratio {s['time_ratio']:.2f} made ratio {s['made_ratio']:.2f} kept ratio {s['kept_ratio']:.1f} "
          f"made/kept {s['made_per_kept_between']:.0f} / {s['made_per_kept_inside']:.1f} states ratio {s['states_ratio']:.0f}")
