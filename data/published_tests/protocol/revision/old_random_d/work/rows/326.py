Q="Continuous variables between different areas (urban, semi-urban and rural) were compared using analysis of variance, while categorical variables were compared using chi-square tests."
QUOTES={f"random_pmc-326-{j}":(Q,"methods") for j in range(1,7)}
def t4(v,a,b,c,na,nb,nc,p,note=""):
    return dict(test_family="contingency_2xk",test_reported=f"chi-square, individuals with high CVD risk, urban (N = {na}) vs semi-urban (N = {nb}) vs rural (N = {nc}), {v} yes/no",method_reported="asymptotic",exact_stat="chisq",counts=[[a,b,c],[na-a,nb-b,nc-c]],reported_p=p,data_source="table 4, derived: no = denominator minus yes (n/N printed)",reconstruction_note="no = N minus n",notes=("rows: yes, no; columns: urban, semi-urban, rural. "+note).strip(),method_quote=Q,method_quote_location="methods")
NEW=[
 dict(test_family="contingency_rxc",test_reported="chi-square, urban (n = 10,209) vs semi-urban (n = 4,228) vs rural (n = 7,656), 10-year risk of CVD (<10%, 10-20%, 20-30%, 30-40%, '<40%', past history of CVD, clinical high-risk)",method_reported="asymptotic",exact_stat="chisq",
   counts=[[6485,2783,5232],[493,229,409],[105,34,75],[4,4,5],[5,1,1],[435,125,205],[2681,1051,1729]],reported_p="<0.001",data_source="table 1, exact",notes="rows: 7 risk classes as printed (the class '<40%' is likely '>40%'); columns: areas. The 7 classes sum to 10,208, 4,227 and 7,656",method_quote=Q,method_quote_location="methods"),
 t4("on blood pressure lowering treatment",485,135,154,3228,1214,2011,"<0.001"),
 t4("on statins treatment",65,11,19,3228,1214,2011,"0.001"),
 t4("on optimal preventive treatment",12,3,2,3228,1211,2011,"0.173","semi-urban denominator printed 1211 in this column (1214 in the other columns)"),
]
