"""Build new_rows.csv and papers_status.csv from work/r<rank>.py.
Each work file defines ROWS (list of dict) and optionally STATUS, N_WITH, NOTE, META.
Row keys: var, groups, shape, counts, p, sig, src, notes; optional: family, exact_stat, stat, recon, err, err_note,
alternative, test_reported (full override)."""
import csv,json,glob,os,re,runpy,sys
from xml.etree import ElementTree as ET
PART=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
B=os.path.abspath(os.path.join(PART,'../../..'))
H=next(csv.reader(open(B+'/inputs/random_pmc.csv')))
old=list(csv.DictReader(open(B+'/inputs/random_pmc.csv')))
allids=set()
for f in glob.glob(B+'/inputs/*.csv'):
    allids|={r['id'] for r in csv.DictReader(open(f))}
pap={r['rank']:r for r in csv.DictReader(open(B+'/protocol/random_pmc/papers.csv')) if r.get('stratum','A') in ('A','')}
def src(pm):
    for d in [PART+'/src',B+'/protocol/revision/new_a2/src',B+'/protocol/revision/old_random_a/src']:
        g=glob.glob(f'{d}/*{pm}.xml')
        if g: return g[0]
def meta_xml(pm):
    t=ET.parse(src(pm)).getroot()
    am=t.find('.//article-meta')
    sn=am.find('.//contrib[@contrib-type="author"]//surname')
    if sn is None: sn=am.find('.//surname')
    jt=t.find('.//journal-meta//journal-id[@journal-id-type="nlm-ta"]')
    if jt is None: jt=t.find('.//journal-meta//journal-id[@journal-id-type="iso-abbrev"]')
    return (sn.text if sn is not None else ''), (jt.text if jt is not None else '')
out=[];st=[]
for f in sorted(glob.glob(PART+'/work/r*.py'),key=lambda x:int(re.findall(r'r(\d+)\.py',x)[0])):
    rank=re.findall(r'r(\d+)\.py',f)[0]
    w=runpy.run_path(f); R=w.get('ROWS',[])
    p=pap[rank]
    prev=[r for r in old if r['id'].startswith(f'random_pmc-{rank}-')]
    js=[int(r['id'].split('-')[-1]) for r in prev if r['id'].split('-')[-1].isdigit()]
    j=max(js) if js else 0
    base=next((r for r in prev if r['counts_public']=='true'),prev[0] if prev else None)
    M=w.get('META',{})
    if base: meta={k:base[k] for k in ['field','doi','citation','journal','year','software_reported']}
    else:
        sn,jt=meta_xml(p['pmcid'])
        meta=dict(field=p['field'],doi=p['doi'],citation=f"{sn} et al. {p['year']}",journal=p['journal'] or jt,year=p['year'],software_reported='not stated')
    meta.update(M)
    for x in R:
        j+=1; rid=f'random_pmc-{rank}-{j}'
        assert rid not in allids, rid
        c=x['counts']
        if x.get('family')=='gof_multinomial': fam='gof_multinomial'
        else:
            nr=len(c); nc=len(c[0])
            fam=x.get('family') or ('contingency_2xk' if min(nr,nc)==2 else 'contingency_rxc')
        es=x.get('exact_stat') or ('mwu' if fam=='rank_ties' else 'chisq')
        tr=x.get('test_reported') or f"Test not named, {x['var']}, {x['groups']} ({x['shape']})"
        row={k:'' for k in H}
        row.update(id=rid,audit='random_pmc',test_family=fam,test_reported=tr,method_reported='unspecified',in_paper='true',
            counts=json.dumps(c),exact_stat=es,alternative=x.get('alternative','two-sided'),alpha='0.05',
            reported_statistic=x.get('stat',''),reported_p=x['p'],reported_significant=x.get('sig',''),data_source=x['src'],
            reconstruction_note=x.get('recon',''),reporting_error_manual=x.get('err',''),reporting_error_note=x.get('err_note',''),
            notes=x['notes'],counts_public='true',method_quote=x.get('quote','none'),method_quote_location=x.get('quote_loc','none'),
            null_probs=json.dumps(x['null_probs']) if 'null_probs' in x else '',**meta)
        if 'method' in x: row['method_reported']=x['method']
        if 'software' in x: row['software_reported']=x['software']
        out.append(row)
    n_new=len(R)
    newst=w.get('STATUS') or (('counts' if (p['status']=='counts' or n_new) else p['status']))
    oldn=int(p['n_recorded'] or 0)
    if n_new or newst!=p['status']:
        st.append(dict(pmcid=p['pmcid'],rank=rank,old_status=p['status'],new_status=newst,old_n_recorded=oldn,new_n_recorded=oldn+n_new))
with open(PART+'/new_rows.csv','w',newline='') as fh:
    wr=csv.DictWriter(fh,H); wr.writeheader(); wr.writerows(out)
with open(PART+'/papers_status.csv','w',newline='') as fh:
    wr=csv.DictWriter(fh,['pmcid','rank','old_status','new_status','old_n_recorded','new_n_recorded']); wr.writeheader(); wr.writerows(st)
print(len(out),'rows;',len(st),'papers changed')
