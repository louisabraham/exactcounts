import json,re,sys
from xml.etree import ElementTree as ET
t=ET.parse(sys.argv[1]).getroot()
txt=lambda e:" ".join("".join(e.itertext()).split())
Q="Associations between menstrual hygiene practices and independent variables were examined using Chi-square tests."
base=dict(field="public health (menstrual hygiene)",doi="10.1371/journal.pone.0346335",citation="X",journal="X",year="2026",software_reported="SPSS 16",method_reported="asymptotic",exact_stat="chisq",test_family="contingency_2xk",method_quote=Q,method_quote_location="methods")
outc={"Table 4":("awareness of menstruation before onset","aware / not aware"),"Table 5":("perceived adequacy of explanation of menstruation","adequate / inadequate"),"Table 6":("hand wash practice","water only / soap and water"),"Table 7":("cleaning of external genitals","water only / soap and water")}
rows=[]
for tw in t.iter("table-wrap"):
    lab=txt(tw.find("label")) if tw.find("label") is not None else ""
    if lab not in outc: continue
    cur=None
    for tr in tw.iter("tr"):
        c=[txt(x) for x in tr]
        if len(c)<4 or not re.match(r"\d",c[2]): continue
        if c[0]: 
            cur=dict(var=c[0],levels=[],a=[],b=[],p=c[4] if len(c)>4 else ""); rows.append((lab,cur))
        cur["levels"].append(c[1]); cur["a"].append(int(c[2].split()[0])); cur["b"].append(int(c[3].split()[0]))
out=[]
for lab,v in rows:
    o,cols=outc[lab]
    r=dict(base); r.update(test_reported=f"Chi-square test, {o} by {v['var'].lower()} ({len(v['levels'])} levels) (2x{len(v['levels'])})",counts=[v["a"],v["b"]],reported_p=v["p"],data_source=f"{lab.lower()}, exact",notes=f"rows: {cols}; columns: {', '.join(v['levels'])}"+("; Table 7 is identical to Table 6 (same counts and p-values)" if lab=="Table 7" else ""))
    out.append(r); print(lab,v["var"],v["a"],v["b"],sum(v["a"])+sum(v["b"]),v["p"])
json.dump(out,open("work/w4/json/r31_raw.json","w"),ensure_ascii=False,indent=0)
