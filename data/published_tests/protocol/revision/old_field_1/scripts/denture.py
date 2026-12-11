import json,re,sys
sys.path.insert(0,'scripts'); from rowlib import *
from xml.etree import ElementTree as ET
t=ET.parse('src/PMC11718097.xml').getroot()
for e in t.iter():
    if isinstance(e.tag,str) and '}' in e.tag: e.tag=e.tag.split('}',1)[1]
def txt(e): return " ".join("".join(e.itertext()).split())
G={'Table 4':('gender',['male','female']),'Table 5':('socioeconomic status',['< min wage','at min wage','> min wage']),'Table 6':('education level',['illiterate','primary school','high school','university']),'Table 7':('smoking',['not using','1-14 per day','> 15 per day'])}
FT={'Table 4':{'*':('Pearson chi-square','asymptotic','chisq','*Pearson Chi-Square Test'),'**':('Pearson chi-square with Yates correction','asymptotic','chisq','**Yates Correction')},
'Table 5':{'*':('Pearson chi-square','asymptotic','chisq','*Pearson Chi-Square Test;'),'**':('Fisher exact test, Monte Carlo corrected','monte_carlo','prob','**Monte Carlo Corrected Fisher’s Exact Test;')},
'Table 7':{'*':('Pearson chi-square','asymptotic','chisq','*Pearson Chi-Square Test;'),'**':('Fisher-Freeman-Halton test','exact','prob','**Fisher Freeman Halton Test.')}}
FT['Table 6']=FT['Table 5']
skipq=('What do you use','Oral mucosal lesions')
R=[];j=0
for tw in t.iter('table-wrap'):
    lab=txt(tw.find('label'))
    if lab not in G: continue
    rows=[[txt(c) for c in tr] for tr in tw.iter('tr')]
    gname,gl=G[lab]; k=len(gl)
    i=0
    while i<len(rows):
        r=rows[i]
        if len(r)==1 or (len(r)>1 and all(x=='' for x in r[1:])):
            q=r[0]; ans=[];i+=1
            while i<len(rows) and len(rows[i])>1 and not all(x=='' for x in rows[i][1:]):
                ans.append(rows[i]); i+=1
            if q.startswith(skipq) or not ans: continue
            stat='';p=''
            for a in ans:
                if len(a)>2+k and a[2+k]: stat,p=a[1+k],a[2+k]; break
            try: M=[[int(re.match(r'\s*(\d+)',a[1+g]).group(1)) for g in range(k)] for a in ans]
            except Exception as e: print('SKIP',lab,q,file=sys.stderr); continue
            if not p: continue
            if lab=='Table 4' and q.startswith('Do you take your dentures off'): continue
            mark='**' if p.endswith('**') else '*'
            tn,mr,es,qt=FT[lab][mark]
            al=[a[0] for a in ans]
            if k==2: cnt=[[M[a][g] for a in range(len(ans))] for g in range(k)]; fam='contingency_2xk' ; orient=f"rows: {gl[0]} / {gl[1]}; columns: "+", ".join(al)
            elif len(ans)==2: cnt=M; fam='contingency_2xk'; orient="rows: "+" / ".join(al)+"; columns: "+", ".join(gl)
            else: cnt=M; fam='contingency_rxc'; orient="rows: "+" / ".join(al)+"; columns: "+", ".join(gl)
            cols=[c for c in range(len(cnt[0])) if sum(row[c] for row in cnt)>0]
            cnt=[[row[c] for c in cols] for row in cnt]
            j+=1
            R.append(dict(_like="med-Denture_night",id=f"med-Denture_{lab.split()[1]}_{j}",test_family=fam,test_reported=f"{tn}, '{q}' by {gname} ({lab})",method_reported=mr,counts=cnt,exact_stat=es,reported_statistic=stat,reported_p=p,data_source=f"{lab}, exact",notes=orient+("; empty column dropped" if len(cols)<len(M[0]) else ""),method_quote=qt,method_quote_location="table footnote"))
        else: i+=1
qm="Yates’s correction, Pearson’s chi-square test, and the Fisher–Freeman–Halton test were employed to compare categorical data, and multiple comparisons were conducted using the Bonferroni Corrected Z Test."
R.append(dict(_like="med-Denture_night",id="med-Denture_T8",test_family="contingency_rxc",test_reported="test not specified (methods list: Yates, Pearson chi-square, Fisher-Freeman-Halton), taking dentures off at night by denture hygiene level (Table 8, 3x3)",method_reported="unspecified",counts=[[45,1,2],[14,5,24],[8,16,3]],exact_stat="chisq",reported_p="< 0.01",data_source="Table 8, exact",notes="rows: good / fair / poor hygiene; columns: yes, none, sometimes",method_quote=qm,method_quote_location="methods"))
R.append(dict(_like="med-Denture_night",id="med-Denture_T9",test_family="contingency_2xk",test_reported="test not specified (methods list), bad denture odor by denture hygiene level (Table 9, 3x2)",method_reported="unspecified",counts=[[2,14,26],[46,29,1]],exact_stat="chisq",reported_p="< 0.01",data_source="Table 9, exact",notes="rows: odor yes / no; columns: good, fair, poor hygiene",method_quote=qm,method_quote_location="methods"))
print(json.dumps(R))
