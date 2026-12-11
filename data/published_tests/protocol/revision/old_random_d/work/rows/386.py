Q="A chi-square test was utilized to compare categorical data."
QUOTES={f"random_pmc-386-{j}":(Q,"methods") for j in range(1,7)}
NEW=[]
def r(v,c,p,ds,rn="",note=""):
    return dict(test_family="contingency_2xk",test_reported=f"chi-square, {v}",method_reported="asymptotic",exact_stat="chisq",counts=c,reported_p=p,data_source=ds,reconstruction_note=rn,notes=note,method_quote=Q,method_quote_location="methods")
# Table 1: variable, levels, before (pem, non), p_before, after (pem, non), p_after
T1=[("differentiation poorly/moderately/well/unknown",[28,102,9,4],[55,171,19,1],"0.475",[26,93,5,1],[27,88,7,3],"0.750"),
("pathologic stage IB/IIA/IIB/IIIA",[21,27,9,86],[37,69,10,130],"0.178",[21,33,5,66],[20,26,9,70],"0.536"),
("type of resection lobectomy/pneumonectomy/wedge",[138,4,1],[235,9,2],"0.894",[123,1,1],[120,4,1],"0.399"),
("performance status 0/1/2",[48,95,0],[43,202,1],"<0.001",[31,94,0],[32,93,0],"1.0"),
("Charlson score 0/1/2/3",[103,25,12,3],[172,57,15,2],"0.349",[89,27,8,1],[90,21,11,3],"0.932"),
("adjuvant radiotherapy no/yes",[103,40],[218,28],"<0.001",[101,24],[101,24],"1.0"),
("chemotherapy cycles <4 / =4 / >4",[4,134,5],[24,210,12],"0.027",[5,115,5],[3,118,4],"0.732")]
for v,a,b,pb,c,d,pa in T1:
    NEW.append(r(f"pemetrexed vs non-pemetrexed, before PSM (n = 143 vs 246), {v}",[a,b],pb,"table 1, exact",note="rows: pemetrexed, non-pemetrexed; columns: levels in printed order"))
    if v.startswith("performance"):
        NEW.append(r(f"pemetrexed vs non-pemetrexed, after PSM (n = 125 vs 125), {v}",[c[:2],d[:2]],pa,"table 1, exact",note="rows: pemetrexed, non-pemetrexed; columns: PS 0, 1; PS 2 is 0 in both groups and dropped"))
    else:
        NEW.append(r(f"pemetrexed vs non-pemetrexed, after PSM (n = 125 vs 125), {v}",[c,d],pa,"table 1, exact",note="rows: pemetrexed, non-pemetrexed; columns: levels in printed order"))
# Table 3: AE, (pem,comp) x 3 comparisons with p
CMP=[("platinum/gemcitabine",56),("platinum/vinorelbine",24),("platinum/paclitaxel+docetaxel",107)]
T3=[("fatigue",(10,11,"0.809"),(6,8,"0.525"),(17,19,"0.715")),("fever",(0,2,"0.495"),(0,1,"1.000"),(0,3,"0.246")),("nausea",(47,52,"0.140"),(21,22,"0.637"),(90,82,"0.169")),
("vomiting",(30,28,"0.705"),(13,10,"0.386"),(56,24,"<0.001")),("mucositis",(1,2,"1.000"),(1,1,"1.000"),(1,2,"1.000")),("constipation",(2,4,"0.679"),(0,6,"0.022"),(3,2,"1.000")),
("rash",(1,1,"1.000"),(1,0,"1.000"),(4,0,"0.121")),("alopecia",(9,5,"0.253"),(1,4,"0.348"),(11,22,"0.037")),("leukopenia",(18,35,"0.001"),(8,11,"0.376"),(37,54,"0.019")),
("neutropenia",(33,48,"0.002"),(15,19,"0.204"),(62,77,"0.032")),("anemia",(22,28,"0.254"),(10,11,"0.771"),(40,49,"0.212")),("thrombocytopenia",(14,15,"0.829"),(4,7,"0.303"),(21,20,"0.862"))]
for ae,*cs in T3:
    for (cn,n),(a,b,p) in zip(CMP,cs):
        NEW.append(r(f"matched platinum/pemetrexed vs {cn} ({n} pairs), {ae} all grades yes/no",[[a,n-a],[b,n-b]],p,"table 3, derived: no = number of matched patients minus yes",f"no = {n} minus yes",
          "rows: pemetrexed, comparator; columns: yes, no. Matched pairs (the test as written treats the groups as independent). Some p-values look like Fisher exact values (for example fever 0/56 vs 2/56, p = 0.495), but the paper names only chi-square"))
# Table 5: 125 matched pairs; denominators from % (125 or 126)
T5=[("fatigue AE",18,126,26,126,"0.184"),("fever AE",1,126,3,126,"0.622"),("nausea AE",102,125,99,125,"0.633"),("nausea SAE",1,126,6,126,"0.12"),
("vomiting AE",64,126,34,126,"<0.001"),("vomiting SAE",0,None,4,126,"0.122"),("mucositis AE",2,126,4,126,"0.684"),("constipation AE",8,126,5,126,"0.393"),("rash AE",4,126,0,None,"0.122"),
("alopecia AE",7,126,29,125,"<0.001"),("alopecia SAE",0,None,3,126,"0.247"),("WBC AE",57,125,98,125,"<0.001"),("WBC SAE",4,126,28,126,"<0.001"),
("neutropenia AE",69,125,95,125,"0.001"),("neutropenia SAE",14,126,56,126,"<0.001"),("anemia AE",44,125,57,126,"0.124"),("thrombocytopenia AE",21,126,24,126,"0.622"),("thrombocytopenia SAE",3,126,3,126,"1")]
for v,a,n1,b,n2,p in T5:
    n1=n1 or (n2); n2=n2 or n1
    NEW.append(r(f"matched pemetrexed vs non-pemetrexed (125 pairs), {v} yes/no",[[a,n1-a],[b,n2-b]],p,"table 5, derived: no = denominator minus yes (denominator from %)",
      f"denominators {n1} and {n2}: the integers that give the printed % (two decimals); Table 5 header says 125 pairs, but several % fit 126" + ("; a 0 cell has no %, its denominator is taken as the other group's" if a==0 or b==0 else ""),
      "rows: pemetrexed, non-pemetrexed; columns: yes, no. Matched pairs (the test as written treats the groups as independent)"))
