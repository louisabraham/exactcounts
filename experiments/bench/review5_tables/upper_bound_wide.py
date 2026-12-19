"""Wide check of the upper bound of meet in the middle for tables (review 5, 19 December 2026),
before its removal: 11 shapes from 2 x 4 to 5 x 5, prob / chisq / llr, p near 0.5, 1e-3, 1e-8,
3 cases, two N per shape; driver rxc with bounds_option 0 (both bounds) and 2 (no upper bound),
on the code of commit e518f68. Usage: python3 upper_bound_wide.py DRIVER [OPTS] [OUT]
(driver built from that commit, as in README.md). Output: results/upper_bound_wide.json.
"""
import sys, os, json, subprocess, importlib.util
from concurrent.futures import ThreadPoolExecutor
R5='/Users/louis/code/fast-multinomial/experiments/bench/review5_tables'
sys.path.insert(0, R5); os.chdir(R5)
spec=importlib.util.spec_from_file_location('r5', os.path.join(R5,'run.py')); m=importlib.util.module_from_spec(spec); sys.argv=['run.py']; spec.loader.exec_module(m)
T=os.path.join(R5,'results')
DRV=sys.argv[1] if len(sys.argv)>1 else f'{T}/driver'
OPTS=[int(x) for x in (sys.argv[2] if len(sys.argv)>2 else '0,2').split(',')]
OUT=sys.argv[3] if len(sys.argv)>3 else f'{T}/upper_bound_wide.json'
shapes={(2,4):(18,20),(2,6):(13,15),(2,8):(10,12),(2,10):(9,10),(3,3):(13,15),(3,4):(10,12),(3,5):(8,10),(3,6):(7,8),(4,4):(7,8),(4,5):(6,7),(5,5):(6,7)}
jobs=[]
for sh,es in shapes.items():
    for e in es:
        for lev in (0.5,1e-3,1e-8):
            for seed in (1,2,3):
                t=m.build(sh,2**e,lev,seed)
                if t is None: continue
                for st in ('prob','chisq','llr'):
                    jobs.append((sh,2**e,lev,seed,st,m.text(t)))
def run(j):
    sh,n,lev,seed,st,txt=j
    d=dict(shape=sh,n=n,lev=lev,seed=seed,st=st)
    for o in OPTS:
        r=subprocess.run([DRV,'rxc',st,str(o),'/dev/null','20'],input=txt,capture_output=True,text=True,timeout=300)
        try: x=json.loads(r.stdout)
        except Exception: x=dict(status='error')
        d[o]=x
    return d
with ThreadPoolExecutor(4) as ex:
    res=list(ex.map(run,jobs))
json.dump(res,open(OUT,'w'))
print(len(res),'cases')
