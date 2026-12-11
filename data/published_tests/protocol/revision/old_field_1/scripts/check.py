# usage: python3 -I check.py <partdir> [<dir with new_rows.csv, quotes.csv>]   checks new_rows.csv and quotes.csv
import csv,json,re,sys,os
from xml.etree import ElementTree as ET
def _load(fn):
    t=ET.parse(fn).getroot()
    for e in t.iter():
        if isinstance(e.tag,str) and '}' in e.tag: e.tag=e.tag.split('}',1)[1]
    a=t.find('.//article')
    return a if a is not None else t
part=sys.argv[1]; outd=sys.argv[2] if len(sys.argv)>2 else part; base=os.path.abspath(os.path.join(part,'..','..','..'))
pm={r['doi']:r['pmcid'] for r in csv.DictReader(open(os.path.join(part,'scripts','pmcids.csv')))}
cache={}
def texts(doi):
    if doi in cache: return cache[doi]
    p=pm.get(doi); fn=os.path.join(part,'src',f'{p}.xml')
    if not p or not os.path.exists(fn): cache[doi]=None; return None
    t=_load(fn)
    a=" ".join(" ".join(t.itertext()).split()); b=" ".join("".join(t.itertext()).split())
    extra=os.path.join(part,'src',f'{p}_extra.txt')   # text read from images/supplements, if any
    if os.path.exists(extra): a+=" "+" ".join(open(extra).read().split()); b+=" "+" ".join(open(extra).read().split())
    cache[doi]=(a,b); return cache[doi]
def norm(s): return " ".join(s.split())
def nows(s): return re.sub(r"\s+","",s)
def quote_ok(q,doi):
    T=texts(doi)
    if T is None: return 'no_text'
    if q.strip() in ('none',''): return 'ok'
    res='ok'
    for piece in q.split('|'):
        for sub in piece.split('...'):
            sub=norm(sub)
            if len(sub)<4: continue
            if sub in T[0] or sub in T[1]: continue
            if nows(sub) in nows(T[1]): res='ok_ws'; continue
            return 'FAIL: '+sub[:80]
    return res
def tok_ok(tok,T):
    tok=tok.strip()
    if not tok: return True
    pat=r"(?<![\d.])"+re.escape(tok)+r"(?![\d])"
    return re.search(pat,T[0]) is not None or re.search(pat,T[1]) is not None
ok=True
# CSV load and JSON
hdr=open(os.path.join(base,'inputs','random_pmc.csv')).readline().strip().split(',')+['method_quote','method_quote_location']
ids=set()
for a in os.listdir(os.path.join(base,'inputs')):
    if a.endswith('.csv'):
        for r in csv.DictReader(open(os.path.join(base,'inputs',a))): ids.add(r['id'])
fn=os.path.join(outd,'new_rows.csv')
if os.path.exists(fn):
    R=list(csv.DictReader(open(fn)))
    if list(R[0].keys())!=hdr if R else False: print('HEADER MISMATCH'); ok=False
    seen=set()
    for r in R:
        if r['id'] in seen or r['id'] in ids: print('DUP ID',r['id']); ok=False
        seen.add(r['id'])
        for c in ('counts','null_probs','power_params','test_params'):
            if r[c]:
                try: json.loads(r[c])
                except Exception: print('BAD JSON',r['id'],c); ok=False
        T=texts(r['doi'])
        if T is None: print('NO TEXT',r['id']); continue
        fails=[]
        if r['counts_public']=='true' and r['counts']:
            c=json.loads(r['counts']); flat=c if not c or not isinstance(c[0],list) else [x for row in c for x in row]
            for x in flat:
                if not tok_ok(str(x),T): fails.append(str(x))
        if r['reported_p'] and not tok_ok(r['reported_p'].lstrip('<>=≤≥ ').replace('p','').strip() if re.match(r'^[<>=≤≥ ]*[\d.]',r['reported_p']) else r['reported_p'],T): fails.append('p:'+r['reported_p'])
        q=quote_ok(r['method_quote'],r['doi'])
        if not q.startswith('ok'): fails.append('quote '+q)
        if fails: print('TOKEN',r['id'],'|',r['data_source'][:40],'|',', '.join(fails[:12]))
    print('new rows:',len(R))
fn=os.path.join(outd,'quotes.csv')
if os.path.exists(fn):
    Q=list(csv.DictReader(open(fn)))
    for r in Q:
        if r['id'] not in ids: print('UNKNOWN ID',r['id'])
    alld={}
    for a in os.listdir(os.path.join(base,'inputs')):
        if a.endswith('.csv'):
            for r in csv.DictReader(open(os.path.join(base,'inputs',a))): alld[r['id']]=r['doi']
    for r in Q:
        q=quote_ok(r['method_quote'],alld.get(r['id'],''))
        if not q.startswith('ok'): print('QUOTE',r['id'],q)
    print('quotes:',len(Q))
