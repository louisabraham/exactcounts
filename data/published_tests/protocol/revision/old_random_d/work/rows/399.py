Q="Chi-squared test was used to compare proportions."
QUOTES={f"random_pmc-399-{j}":(Q,"methods") for j in range(1,7)}
N=[84,61,45,408,17,120,45]
def r(v,c,p,note=""):
    return dict(test_family="contingency_2xk",test_reported=f"chi-squared (methods: chi-squared to compare proportions), 7 donor groups (AS, AM, ECS, ECM, LCS, LCM, ES), {v} yes/no",method_reported="asymptotic",exact_stat="chisq",counts=[c,[n-x for n,x in zip(N,c)]],reported_p=p,data_source="table 1, derived: no = group n minus yes",reconstruction_note="no = group n (84, 61, 45, 408, 17, 120, 45) minus yes",notes=("rows: yes, no; columns: AS, AM, ECS, ECM, LCS, LCM, ES. "+note).strip(),method_quote=Q,method_quote_location="methods")
NEW=[r("positive SARS-CoV-2 PCR",[84,61,40,356,16,63,0],"0.000","ECM printed 356 (86.7%); 356/408 is 87.3%"),
     r("IgG anti SARS-CoV-2 positive",[59,22,43,292,17,96,0],"0.000"),
     r("IgM anti SARS-CoV-2 positive",[57,23,37,173,9,45,0],"0.000")]
UNC_NOTE="diabetes and COVID treatment rows not recorded: their percentages use other denominators that cannot all be derived (for example 0 (0.0%))"
