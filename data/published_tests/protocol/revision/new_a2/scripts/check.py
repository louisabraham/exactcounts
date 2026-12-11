import csv,json,glob,re,os,sys
from xml.etree import ElementTree as ET
PART=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
pap={r['doi']:r['rank'] for r in csv.DictReader(open(os.path.join(PART,'papers.csv')))}
cache={}
def text(rank):
    if rank not in cache:
        f=glob.glob(os.path.join(PART,'src',f'{rank}_*.xml'))[0]
        s=' '.join(' '.join(ET.parse(f).getroot().itertext()).split())
        cache[rank]=s
    return cache[rank]
def nums(s):
    out=set(re.findall(r'\d+',s))
    out|=set(re.findall(r'\d+',re.sub(r'(?<=\d),(?=\d{3}\b)','',s)))
    out|=set(re.findall(r'\d+',re.sub(r'(?<=\d) (?=\d{3}\b)','',s)))
    return out
rows=list(csv.DictReader(open(os.path.join(PART,'new_rows.csv'))))
fails_c=[];fails_p=[];fails_q=[]
for r in rows:
    rank=r['id'].split('-')[1]; s=text(rank); ns=nums(s); sn=s.replace(' ','')
    if r['counts_public']=='true':
        c=json.loads(r['counts']); flat=[x for row in (c if isinstance(c[0],list) else [c]) for x in row]
        miss=[x for x in flat if str(x) not in ns]
        if miss:
            ds=r['data_source']
            kind='image' if 'image' in ds else 'rebuilt' if ds.startswith('rebuilt') else 'derived' if 'derived' in ds else 'EXACT'
            fails_c.append((kind,r['id'],ds[:60],miss))
        p=r['reported_p']
        if p:
            core=re.sub(r'\s*\(.*\)$','',p).strip()
            core=core.replace(' ','')
            if core and core not in sn and core.lstrip('p=P').lstrip('=') not in sn:
                fails_p.append((r['id'],p))
    q=r['method_quote']
    if q and q!='none':
        for part in q.split('|'):
            if ' '.join(part.split()) not in s: fails_q.append((r['id'],part[:80]))
print('rows',len(rows))
print('COUNT token misses',len(fails_c))
import collections
print(collections.Counter(x[0] for x in fails_c))
for x in fails_c:
    if x[0]=='EXACT' or '-v' in sys.argv: print('  ',x)
print('P misses',len(fails_p))
for x in fails_p: print('  ',x)
print('QUOTE misses',len(fails_q))
for x in fails_q: print('  ',x)
