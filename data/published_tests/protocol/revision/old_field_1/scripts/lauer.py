import json,re,sys
sys.path.insert(0,'scripts'); from rowlib import *
from xml.etree import ElementTree as ET
t=ET.parse('src/PMC6406909.xml').getroot()
for e in t.iter():
    if isinstance(e.tag,str) and '}' in e.tag: e.tag=e.tag.split('}',1)[1]
def txt(e): return " ".join("".join(e.itertext()).split())
G={'Table 1':['never','ever'],'Table 2':['never','ever'],'Table 3':['< 4 months','>= 4 months'],'Table 4':['< 4 months','>= 4 months'],'Table 5':['accommodation','healthcare','retail','other'],'Table 6':['accommodation','healthcare','retail','other']}
FOOT="p-Value based on Fisher’s exact tests or Fisher’s exact tests with Freeman and Halton’s adaptations for RxC tables."
old={('Table 1',x) for x in ('Age','Race/Ethnicity','Status','Industry','Hoping to Feed','Received Information')}
R=[];skip=[]
for tw in t.iter('table-wrap'):
    lab=txt(tw.find('label'))
    if lab not in G: continue
    gl=G[lab]; k=len(gl)
    rows=[[txt(c) for c in tr] for tr in tw.iter('tr')]
    blocks=[];cur=None
    for r in rows:
        ns=[int(x) for x in re.findall(r'\(n = (\d+)\)',' | '.join(r))]
        if not ns: continue
        cells=r
        # group counts are the last k (n = ..) values of the row (Tables 1-2 have an Overall column first)
        cnt=ns[-k:]
        pcell=cells[-1] if (re.match(r'^[<>]?\s*[01]\.\d+',cells[-1]) and '(n =' not in cells[-1]) else ''
        labels=[c for c in cells if c and '(n =' not in c and c!=pcell]
        if pcell:
            cur=dict(p=pcell,labels=labels,levels=[],rows=[]); blocks.append(cur)
        if cur is None: continue
        cur['levels'].append(labels[-1] if labels else '?'); cur['rows'].append(cnt)
    for b in blocks:
        name=b['labels'][-2] if len(b['labels'])>=2 else b['labels'][0]
        if any(lab==a and name.startswith(b) for a,b in old): continue
        M=[r for r in b['rows'] if sum(r)>0]; lv=[l for l,r in zip(b['levels'],b['rows']) if sum(r)>0]
        if k==2:
            if len(M)<3: skip.append((lab,name,'k<3')); continue
            cnt=[[r[0] for r in M],[r[1] for r in M]]; fam='contingency_2xk'; n=f"rows: {gl[0]} / {gl[1]}; columns: "+", ".join(lv)
        else:
            cols=[c for c in range(k) if sum(r[c] for r in M)>0]
            M=[[r[c] for c in cols] for r in M]
            if len(cols)<3 and len(M)<3: skip.append((lab,name,'k<3')); continue
            cnt=M; fam='contingency_2xk' if len(M)==2 else 'contingency_rxc'; n="rows: "+" / ".join(lv)+"; columns: "+", ".join(gl[c] for c in cols)
        tn="Fisher exact test" if (len(cnt)==2 and len(cnt[0])==2) else "Fisher-Freeman-Halton exact test"+(" (Monte Carlo, 10,000,000 samples)" if k==4 else "")
        R.append(dict(_like="medicine_h-lauer-age",id=f"medicine_h-lauer-{lab.split()[1]}-{re.sub('[^a-z]','',name.lower())[:14]}",test_family=fam,test_reported=f"{tn}, {name} by {'breastfeeding initiation' if lab in ('Table 1','Table 2') else 'breastfeeding duration' if lab in ('Table 3','Table 4') else 'industry'} ({lab})",method_reported=("monte_carlo" if k==4 else "exact"),counts=cnt,exact_stat="prob",reported_p=b['p'],data_source=f"{lab}, exact",notes=n+"; levels with no count dropped; Not Reported kept as printed",method_quote="1"+FOOT if lab in ('Table 1',) else ("1p-Value was based on Fisher’s exact tests or Fisher’s exact tests with Freeman and Halton’s adaptations for RxC tables."),method_quote_location="table footnote"))
print(json.dumps(R)); print(skip,file=sys.stderr)
