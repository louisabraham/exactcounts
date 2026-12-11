import json,csv,re
from scipy.stats import chi2_contingency, fisher_exact, chisquare
rows=list(csv.DictReader(open('/Users/louis/code/fast-multinomial/data/published_tests/protocol/revision/new_a4/new_rows.csv')))
def pval(r):
    c=json.loads(r['counts'])
    if r['test_family']=='gof_multinomial':
        n=sum(c); pr=json.loads(r['null_probs']); e=[x*n/sum(pr) for x in pr]; return chisquare(c,e)[1],None
    t=[row for row in c]
    cols=[j for j in range(len(t[0])) if sum(x[j] for x in t)>0]; t=[[x[j] for j in cols] for x in t]
    t=[x for x in t if sum(x)>0]
    if len(t)<2 or len(t[0])<2: return None,None
    p=chi2_contingency(t,correction=False)[1]
    pf=fisher_exact(t)[1] if len(t)==2 and len(t[0])==2 else None
    pc=chi2_contingency(t,correction=True)[1] if len(t)==2 and len(t[0])==2 else None
    return p,(pf,pc)
bad=[]
for r in rows:
    if not r['counts']: continue
    p,alt=pval(r)
    if p is None: continue
    rp=r['reported_p'].replace(' ','')
    m=re.search(r'(\d*\.?\d+)',rp)
    if not m: continue
    v=float(m.group(1))
    cands=[p]+[x for x in (alt or ()) if x is not None]
    if rp.startswith('<'): ok=any(x<v*1.05 for x in cands)
    elif rp.startswith('>'): ok=any(x>v*0.95 for x in cands)
    else:
        dec=len(m.group(1).split('.')[-1]) if '.' in m.group(1) else 0
        tol=max(0.5*10**-dec*1.5, v*0.1)
        ok=any(abs(x-v)<=tol for x in cands)
    if not ok: bad.append((r['id'],r['reported_p'],['%.3g'%x for x in cands],r['counts'][:70]))
for b in bad: print(b)
print(len(bad))
