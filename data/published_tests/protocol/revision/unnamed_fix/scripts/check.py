import csv,json,glob,re,os,sys,math
from xml.etree import ElementTree as ET
from scipy.stats import chi2_contingency,fisher_exact
PART=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
B=os.path.abspath(os.path.join(PART,'../../..'))
pm={r['rank']:r['pmcid'] for r in csv.DictReader(open(B+'/protocol/random_pmc/papers.csv')) if r.get('stratum','A') in ('A','')}
def src(p):
    for d in [PART+'/src',B+'/protocol/revision/new_a2/src',B+'/protocol/revision/old_random_a/src']:
        g=glob.glob(f'{d}/*{p}.xml')
        if g: return g[0]
cache={}
def text(rank):
    if rank not in cache: cache[rank]=' '.join(' '.join(ET.parse(src(pm[rank])).getroot().itertext()).split())
    return cache[rank]
def nums(s):
    out=set(re.findall(r'\d+',s)); out|=set(re.findall(r'\d+',re.sub(r'(?<=\d)[, ](?=\d{3}\b)','',s))); return out
def parse_p(s):
    s=s.replace('·','.').replace(' ','')
    m=re.match(r'^(p=|P=)?([<>≤≥]?)=?(\d*\.?\d+(?:[eE]-?\d+)?)',s)
    if not m: return None
    return m.group(2),float(m.group(3))
rows=list(csv.DictReader(open(PART+'/new_rows.csv')))
ids=[r['id'] for r in rows]; assert len(ids)==len(set(ids))
for f in glob.glob(B+'/inputs/*.csv'):
    assert not (set(ids)&{r['id'] for r in csv.DictReader(open(f))}), f
bad=[];tok=[]
for r in rows:
    rank=r['id'].split('-')[1]; c=json.loads(r['counts'])
    if r['test_family']=='gof_multinomial':
        from scipy.stats import chisquare
        pr=json.loads(r['null_probs']); n=sum(c); g=chisquare(c,[q*n for q in pr])
        print(f"{r['id']:20s} p={r['reported_p']:14s} GOF stat={g[0]:.4g} p={g[1]:.4g} (printed stat {r['reported_statistic']})")
        ns=nums(text(rank)); miss=[x for x in c if str(x) not in ns]
        if miss: tok.append((r['id'],r['data_source'][:50],miss))
        continue
    s=text(rank); ns=nums(s)
    miss=[x for row in c for x in row if str(x) not in ns]
    if miss: tok.append((r['id'],r['data_source'][:50],miss))
    import numpy as np
    a=np.array(c); a=a[:,a.sum(0)>0]; a=a[a.sum(1)>0]
    pc=chi2_contingency(a,correction=False)[1] if a.shape[0]>1 and a.shape[1]>1 else float('nan')
    py=chi2_contingency(a,correction=True)[1] if a.shape==(2,2) else pc
    pf=fisher_exact(a)[1] if a.shape==(2,2) else float('nan')
    pp=parse_p(r['reported_p'])
    ok='?'
    if pp:
        op,v=pp; cands=[x for x in (pc,py,pf) if not math.isnan(x)]
        if op in('<','≤'): ok=any(x<v*1.0001 for x in cands) or any(x<v*1.5 for x in cands) and 'near'
        elif op in('>','≥'): ok=any(x>v*0.9999 for x in cands)
        else:
            dec=len(r['reported_p'].split('.')[-1]) if '.' in r['reported_p'] else 3
            tol=max(0.5*10**-dec*1.01, 0.1*v)
            ok=any(abs(x-v)<=tol for x in cands)
    else:
        sig=r['reported_significant']; 
        if sig: ok=(pc<0.05)==(sig=='true')
    line=f"{r['id']:20s} p={r['reported_p']:14s} chi={pc:.4g} yates={py:.4g} fisher={pf:.4g} {'OK' if ok is True else 'NOFIT' if ok is False else ok}"
    print(line)
    if ok is False: bad.append(line)
qf=[]
for r in rows:
    q=r['method_quote']
    if q and q!='none':
        t=text(r['id'].split('-')[1]).replace(' ','')
        for part in q.split('|'):
            if part.replace(' ','') not in t: qf.append((r['id'],part[:60]))
print('\nQUOTE misses (white space removed)',len(qf))
for x in qf: print('  ',x)
print('\nTOKEN misses',len(tok))
for x in tok: print('  ',x)
print('\nNOFIT',len(bad))
for x in bad: print('  ',x)
