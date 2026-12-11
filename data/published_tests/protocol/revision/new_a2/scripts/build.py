import csv,json,glob,os,re,sys
from xml.etree import ElementTree as ET
HERE=os.path.dirname(os.path.abspath(__file__)); PART=os.path.dirname(HERE)
BASE=os.path.join(PART,'../../..')
hdr=next(csv.reader(open(os.path.join(BASE,'inputs/random_pmc.csv'))))+['method_quote','method_quote_location']
phdr=next(csv.reader(open(os.path.join(BASE,'protocol/random_pmc/papers.csv'))))+['stratum']
sample={int(r['rank']):r for r in csv.DictReader(open(os.path.join(BASE,'protocol/random_pmc/sample.csv')))}
def yn(yes,ns): return [list(yes),[n-y for y,n in zip(yes,ns)]]
def meta(rank):
    f=glob.glob(os.path.join(PART,'src',f'{rank}_*.xml'))
    s=sample[rank]; au=''
    if f:
        t=ET.parse(f[0]).getroot()
        for c in t.iter('contrib'):
            if c.get('contrib-type')=='author':
                sn=c.find('.//surname')
                if sn is not None: au=''.join(sn.itertext()).strip()
                else:
                    cn=c.find('.//collab'); au=' '.join(''.join(cn.itertext()).split()) if cn is not None else ''
                break
    return s,au
def minexp(c):
    rs=[sum(r) for r in c]; cs=[sum(x) for x in zip(*c)]; n=sum(rs)
    return min(a*b/n for a in rs for b in cs)
rows=[];papers=[]
for rank in range(506,611):
    fn=os.path.join(PART,'work',f'r{rank}.py')
    if not os.path.exists(fn): print('MISSING',rank); continue
    g={'yn':yn}; exec(open(fn).read(),g)
    P,R=g['P'],g['R']; s,au=meta(rank)
    cit=f"{au} et al. {s['year']}" if au else s['year']
    papers.append(dict(rank=rank,pmcid=s['pmcid'],doi=s['doi'].lower(),year=s['year'],journal=s['journal'],field=P['field'],status=P['status'],
        n_tests_on_counts=P['ntc'],n_with_counts=P['nwc'],n_recorded=sum(1 for r in R if r.get('cp','true')=='true'),note=P['note'],stratum='A'))
    jc=js=0
    for r in R:
        cp=r.get('cp','true')
        if cp=='true': jc+=1; rid=f'random_pmc-{rank}-{jc}'
        else: js+=1; rid=f'random_pmc-{rank}-s{js}'
        st=r.get('stat',P.get('stat','chisq'))
        if st=='auto': st='prob' if minexp(r['counts'])<5 else 'chisq'
        d=dict(id=rid,audit='random_pmc',field=P['field'],doi=s['doi'].lower(),citation=r.get('cit',cit),journal=s['journal'],year=s['year'],
          test_family=r.get('fam',P.get('fam','contingency_2xk')),test_reported=r['test'],software_reported=r.get('sw',P.get('sw','not stated')),
          method_reported=r.get('meth',P.get('meth','asymptotic')),in_paper='true',
          counts=json.dumps(r['counts']) if cp=='true' else '',null_probs=json.dumps(r['nullp']) if 'nullp' in r else '',power_params='',
          test_params=json.dumps(r['tparams']) if 'tparams' in r else '',exact_stat=st if cp=='true' else '',
          alternative=r.get('alt','two-sided') if cp=='true' else '',alpha=r.get('alpha','0.05') if cp=='true' else '',reported_statistic=r.get('rstat',''),
          reported_p=r.get('p',''),reported_significant=r.get('sig',''),data_source=r.get('ds',''),reconstruction_note=r.get('recon',''),
          reporting_error_manual=r.get('err',''),reporting_error_note=r.get('errnote',''),notes=r.get('notes',''),counts_public=cp,
          k_paper=r.get('kp',''),r_paper=r.get('rp',''),n_paper=r.get('np',''),n_tests_same_size=r.get('nsame',''),why_not_exact='',
          data_availability=r.get('da',''),method_quote=r.get('q',P.get('q','')),method_quote_location=r.get('ql',P.get('ql','')))
        rows.append(d)
with open(os.path.join(PART,'new_rows.csv'),'w',newline='') as f:
    w=csv.DictWriter(f,hdr); w.writeheader(); w.writerows(rows)
with open(os.path.join(PART,'papers.csv'),'w',newline='') as f:
    w=csv.DictWriter(f,phdr); w.writeheader(); w.writerows(papers)
print(len(papers),'papers',len(rows),'rows')
