Q="Group comparisons were performed using Fisher's exact test or median test, as appropriate."
BASE=dict(field="medicine (haematology, transplant infections)",doi="10.1093/ofid/ofaf800",citation="Martínez-López et al. 2026",journal="Open Forum Infect Dis",year="2026",software_reported="not stated",method_reported="exact",exact_stat="prob",method_quote=Q,method_quote_location="methods")
R=[]
g2=[151,41,22]; L2="URTD only (n=151), possible LRTD (n=41), proven LRTD (n=22)"
def bin3(name,y,p,ns,lab,tab,ds_extra=""):
    no=[a-b for a,b in zip(ns,y)]
    R.append(dict(test_family="contingency_2xk",test_reported=f"Fisher exact test, {name}, {lab} (2x{len(ns)})",counts=[y,no],reported_p=p,data_source=f"{tab}, derived: n minus yes",notes=f"rows: {name} yes / no (derived); columns: {lab}{ds_extra}"))
def multi(name,rows,p,lab,cols,tab,extra=""):
    fam="contingency_rxc" if len(rows)>2 else "contingency_2xk"
    R.append(dict(test_family=fam,test_reported=f"Fisher exact test, {name} ({len(cols)} levels), {lab} ({len(rows)}x{len(cols)})",counts=rows,reported_p=p,data_source=f"{tab}, exact",notes=f"rows: {lab}; columns: {', '.join(cols)}{extra}"))
T2="table 2"
for name,y,p in [("ATG as part of conditioning",[33,9,8],".31"),("positive recipient CMV serology",[120,30,19],".45"),("donor female to male recipient",[35,10,4],".84")]:
    bin3(name,y,p,g2,L2,T2)
multi("GvHD prophylaxis",[[19,60,72],[3,13,25],[3,7,12]],".59",L2,["tacrolimus and sirolimus","post-Cy","calcineurin inhibitors-based"],T2)
multi("type of donor",[[51,31,35,32,2],[17,7,7,10,0],[9,3,2,8,0]],".62",L2,["HLA-identical sibling","HLA-identical unrelated","HLA-mismatched unrelated","haploidentical family","HLA-mismatched sibling"],T2)
for name,y,p in [("donor/recipient HLA mismatch",[65,17,11],".79"),("ANC < 0.5 x 10^9/L",[3,3,3],".01"),("ALC < 0.2 x 10^9/L",[4,3,6],".0003"),("age >= 40 y",[98,32,19],".05"),("myeloablative conditioning regimen",[66,20,10],".93"),("corticosteroids",[49,20,15],".0027"),("recent allo-HCT or pre-engraftment",[6,2,1],".87"),("active GvHD",[67,22,16],".04")]:
    bin3(name,y,p,g2,L2,T2)
multi("ISI risk",[[68,80,3],[13,25,3],[3,13,6]],".00001",L2,["low","moderate","high"],T2)
for name,y,p in [("on immunosuppressants",[102,29,18],".43"),("ALC < 0.1 x 10^9/L",[4,3,3],".02"),("ALC < 0.5 x 10^9/L",[20,11,8],".01"),("ALC < 1 x 10^9/L",[58,20,12],".26")]:
    bin3(name,y,p,g2,L2,T2)
multi("influenza type",[[115,30,6],[28,13,0],[17,5,0]],".30",L2,["A","B","C"],T2)
bin3("oseltamivir therapy",[117,37,21],".08",g2,L2,T2)
multi("influenza vaccine",[[44,90,17],[3,33,5],[1,19,2]],".007",L2,["yes","no","vaccination-ineligible"],T2)
for name,y,p in [("BAL",[1,7,22],"<.0001"),("hospital admission",[17,28,19],"<.0001"),("ICU admission",[1,3,7],"<.0001"),("oxygen support",[3,12,12],"<.0001")]:
    bin3(name,y,p,g2,L2,T2)
# Table 3
T3="table 3"
ga=[142,48]; La="unvaccinated (n=142), vaccinated (n=48)"
gb=[142,48,24]; Lb="unvaccinated (n=142), vaccinated (n=48), ineligible (n=24)"
FA="; P-value a (vaccinated vs unvaccinated, ineligible excluded)"
FB="; P-value b (comparison among the 3 groups)"
bins=[("recipient CMV positive",[116,35,18],".21",".38"),("prior HCT",[37,14,10],".7",".3"),("ATG as part of conditioning",[40,7,3],".08",".07")]
def tb(lst):
    for name,y,pa,pb in lst:
        if pa: bin3(name,y[:2],pa,ga,La,T3,FA)
        if pb: bin3(name,y,pb,gb,Lb,T3,FB)
tb(bins)
def tm(name,rows,pa,pb,cols,extra=""):
    multi(name,rows[:2],pa,La,cols,T3,FA)
    multi(name,rows,pb,Lb,cols,T3,FB+extra)
tm("GvHD prophylaxis",[[23,36,83],[2,28,18],[0,16,6]],".001",".001",["tacrolimus and sirolimus","post-Cy","calcineurin inhibitors-based"],"; ineligible row sums to 22, not 24 (printed 6 (33))")
tm("type of donor",[[54,26,38,23,1],[14,13,7,13,1],[9,5,5,5,0]],".2",".46",["HLA-identical sibling","HLA-identical unrelated","HLA-mismatched unrelated","haploidentical family","HLA-mismatched sibling"])
tb([("donor/recipient HLA mismatch",[62,21,10],".99",".98"),("female donor to male recipient",[31,11,7],".9",".73")])
tm("stem cell source",[[111,27,4],[39,7,2],[19,5,0]],".72",".82",["PB","UCB","BM"],"; the UCB and BM counts look swapped compared with Table 1 (UCB 3, BM 27); copied as printed")
tm("transplant period",[[6,32,46,58],[5,18,18,7],[3,11,8,2]],".005",".001",[">=2020","2017-2019","2014-2016","<2014"])
tb([("ANC < 0.5 x 10^9/L",[3,1,5],".9",".001"),("ALC < 0.2 x 10^9/L",[5,0,8],".33",".001"),("age >= 40 y",[101,32,16],".6",".79"),("myeloablative conditioning regimen",[69,21,11],".61",".83"),("corticosteroids",[63,14,7],".06",".083"),("recent allo-HCT or pre-engraftment",[0,0,9],"",".001"),("active GvHD",[82,18,5],".02",".001")])
tm("ISI risk",[[54,82,6],[20,28,0],[10,8,6]],".34",".001",["low","moderate","high"])
tb([("on immunosuppressants",[101,25,23],".02",".001"),("ALC < 0.1 x 10^9/L",[2,0,8],".9",".001"),("ALC < 0.5 x 10^9/L",[25,2,15],".02",".001"),("ALC < 1 x 10^9/L",[60,11,19],".02",""),("oseltamivir therapy",[104,39,19],".2",".3"),("LRTD",[52,4,7],".001",".001")])
tm("time from allo-HCT to influenza",[[21,39,82],[1,12,35],[24,0,0]],".05",".001",["until d +180","181 d-1 y",">1 y"])
