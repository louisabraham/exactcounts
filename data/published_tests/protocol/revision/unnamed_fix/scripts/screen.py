import csv,re,sys,glob,os,json
from xml.etree import ElementTree as ET
B='/Users/louis/code/fast-multinomial/data/published_tests'
P=[p for p in csv.DictReader(open(B+'/protocol/random_pmc/papers.csv')) if p['rank'].isdigit() and (1<=int(p['rank'])<=100 or 506<=int(p['rank'])<=610) and p.get('stratum','A') in ('A','')]
rows=list(csv.DictReader(open(B+'/inputs/random_pmc.csv')))
def find(pm):
    for d in [B+'/protocol/revision/unnamed_fix/src',B+'/protocol/revision/new_a2/src',B+'/protocol/revision/old_random_a/src']:
        g=glob.glob(f'{d}/*{pm}.xml')+glob.glob(f'{d}/{pm}*.xml')
        if g: return g[0]
def txt(e): return " ".join(" ".join(e.itertext()).split())
pv=re.compile(r'^\s*[<>=≤]?\s*(0?\.\d+|1\.0+|1|<\s*0?\.\d+|NS|ns|n\.s\.)[*a-z†‡§]*\s*$')
cnt=re.compile(r'\b\d+\s*\(\s*\d+(\.\d+)?\s*%?\s*\)|\b\d+\s*/\s*\d+\b')
out={}
for p in P:
    r=int(p['rank']); f=find(p['pmcid'])
    info={'rank':r,'pmcid':p['pmcid'],'status':p['status'],'n_rec':p['n_recorded'],'file':f,'tables':[]}
    if f:
        t=ET.parse(f).getroot()
        for tw in t.iter('table-wrap'):
            lab=tw.find('label'); lab=txt(lab) if lab is not None else ''
            cap=tw.find('caption'); cap=txt(cap) if cap is not None else ''
            cells=[txt(c) for c in tw.iter() if c.tag in('td','th')]
            hdr=" ".join(txt(c) for c in tw.iter('th'))
            np_=sum(1 for c in cells if pv.match(c))
            nc=sum(1 for c in cells if cnt.search(c))
            hasP=bool(re.search(r'\bp\b|p-?value|p ?value|sig',hdr,re.I))
            foot=" ".join(txt(x) for x in tw.iter('table-wrap-foot'))
            img=len(list(tw.iter('graphic')))>0 and not cells
            info['tables'].append(dict(lab=lab,cap=cap[:150],np=np_,nc=nc,hasP=hasP,foot=foot[:300],img=img))
    info['rows']=[(x['id'],x['test_reported'][:70],x['data_source'][:25]) for x in rows if x['id'].startswith(f'random_pmc-{r}-')]
    out[r]=info
json.dump(out,open(sys.argv[1],'w'),indent=0)
