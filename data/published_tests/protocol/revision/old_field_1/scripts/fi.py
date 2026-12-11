import json,re,sys
sys.path.insert(0,'scripts'); from rowlib import *
from xml.etree import ElementTree as ET
t=ET.parse('src/PMC12551201.xml').getroot()
for e in t.iter():
    if isinstance(e.tag,str) and '}' in e.tag: e.tag=e.tag.split('}',1)[1]
def txt(e): return " ".join("".join(e.itertext()).split())
CFG={'Table 1':(1,3,5,'before / during the pandemic','*Chi-square test ** Independent t test.'),'Table 2':(3,5,7,'FI / FS','** Chi-square test.'),'Table 3':(1,3,5,'before / during the pandemic','* Chi-square test.'),'Table 4':(1,3,5,'FI / FS','* Chi-square test.')}
R=[];j=0;sk=[]
for tw in t.iter('table-wrap'):
    lab=txt(tw.find('label'))
    if lab not in CFG: continue
    a,b,pc,orient,q=CFG[lab]
    rows=[[txt(c) for c in tr] for tr in tw.iter('tr')][2:]
    i=0
    while i<len(rows):
        r=rows[i]
        if all(x=='' for x in r[1:]):
            name=r[0]; lev=[]; i+=1
            while i<len(rows) and not all(x=='' for x in rows[i][1:]): lev.append(rows[i]); i+=1
            if len(lev)<3: continue
            try:
                A=[int(l[a]) for l in lev]; B=[int(l[b]) for l in lev]
            except Exception: sk.append((lab,name)); continue
            p=next((l[pc] for l in lev if len(l)>pc and l[pc]),'')
            if not p: sk.append((lab,name,'nop')); continue
            j+=1
            n=f"rows: {orient}; columns: "+", ".join(l[0] for l in lev)
            if lab in ('Table 1','Table 3'): n+="; the same students before and during the pandemic (paired data), tested as independent"
            R.append(dict(_like="med-Power_menstrual",id=f"med-FI_{lab.split()[1]}_{j}",test_family="contingency_2xk",test_reported=f"Pearson chi-square, {name.rstrip('. …')} ({lab}, 2x{len(lev)})",method_reported="asymptotic",counts=[A,B],exact_stat="chisq",reported_p=p.replace(' *','*'),data_source=f"{lab}, exact",notes=n,method_quote=q,method_quote_location="table footnote"))
        else: i+=1
print(json.dumps(R)); print(sk,file=sys.stderr)
