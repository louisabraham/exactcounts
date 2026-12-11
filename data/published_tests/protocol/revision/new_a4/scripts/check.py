import csv,json,re,glob,sys,unicodedata
from xml.etree import ElementTree as ET
OUT='/Users/louis/code/fast-multinomial/data/published_tests/protocol/revision/new_a4/'
BASE='/Users/louis/code/fast-multinomial/data/published_tests/'
rows=list(csv.DictReader(open(OUT+'new_rows.csv')))
papers={int(p['rank']):p for p in csv.DictReader(open(OUT+'papers.csv'))}
# ids
ids=[r['id'] for r in rows]; assert len(ids)==len(set(ids)),'dup ids'
old=set()
for f in glob.glob(BASE+'inputs/*.csv'):
    for r in csv.DictReader(open(f)): old.add(r['id'])
print('ids clash with inputs:',[i for i in ids if i in old])
for r in rows:
    if r['counts']: json.loads(r['counts'])
    if r['null_probs']: json.loads(r['null_probs'])
# texts
def texts(pmc):
    t=ET.parse(OUT+'src/'+pmc+'.xml').getroot()
    a=' '.join(''.join(t.itertext()).split()); b=' '.join(' '.join(t.itertext()).split())
    return a,b
def norm(s): return unicodedata.normalize('NFKC',s)
cache={}
fail_tok=[];fail_q=[]
for r in rows:
    rank=int(r['id'].split('-')[1]); pmc=papers[rank]['pmcid']
    if pmc not in cache:
        a,b=texts(pmc); nums=set(x.replace(',','') for x in re.findall(r'\d[\d,]*\.?\d*',a+' '+b))
        cache[pmc]=(a,b,nums)
    a,b,nums=cache[pmc]
    if r['counts']:
        c=json.loads(r['counts']); flat=c if isinstance(c[0],int) else [x for row in c for x in row]
        miss=sorted(set(str(x) for x in flat if str(x) not in nums))
        pm=re.findall(r'\d*\.?\d+(?:[eE]-?\d+)?',r['reported_p'])
        nsp=a.replace(' ','')+'|'+b.replace(' ','')
        pmiss=[x for x in pm if x not in nsp]
        if miss or pmiss:
            ds=r['data_source']
            why='image' if 'image' in ds else ('derived' if 'derived' in ds else ('rebuilt' if 'rebuilt' in ds else 'UNEXPLAINED'))
            fail_tok.append((why,r['id'],ds,miss,pmiss))
    q=r['method_quote']
    if q and q!='none':
        for part in q.split('|'):
            p=norm(' '.join(part.split()))
            ok=any(p in norm(x) for x in (a,b)) or p.replace(' ','') in norm(a).replace(' ','')
            if not ok: fail_q.append((r['id'],part[:120]))
print('token failures',len(fail_tok))
import collections
print(collections.Counter(f[0] for f in fail_tok))
for f in fail_tok:
    if f[0]=='UNEXPLAINED' or (f[0]=='derived' and f[4]): print('  ',f)
json.dump(fail_tok,open('/private/tmp/claude-502/-Users-louis-code-fast-multinomial/f33bcc18-8af3-41af-8611-853149f8a83b/scratchpad/a4/tokfail.json','w'))
print('quote failures',len(fail_q))
for f in sorted(set(fail_q)): print('  ',f)
