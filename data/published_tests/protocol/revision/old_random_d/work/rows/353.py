Q="The Chi‐squared test or Fisher's test was used to compare the categorical variables when appropriate."
QUOTES={f"random_pmc-353-{j}":(Q,"methods") for j in range(1,7)}
def r(v,a,n1,b,n2,p,ds="table 4, derived: no = denominator minus yes",rn=""):
    return dict(test_family="contingency_2xk",test_reported=f"chi-squared or Fisher exact when appropriate (not stated per row), PARM (n = 37) vs NPARM (n = 11) genotype, {v} yes/no",method_reported="unspecified",counts=[[a,n1-a],[b,n2-b]],reported_p=p,data_source=ds,reconstruction_note=rn or f"no = {n1} (PARM) and {n2} (NPARM) minus yes",notes="rows: PARM, NPARM; columns: yes, no",method_quote=Q,method_quote_location="methods")
NEW=[r("neurological complication",24,37,5,11,"0.421"),r("seizure",14,37,1,11,"0.151"),r("CHD",24,37,3,11,"0.063"),
 r("endotracheal intubation",28,36,10,10,"0.179","table 4, derived: no = denominator minus yes (denominator from %)","denominators 36 and 10: the only integers that give 77.8% and 100.0%")]
UNC_NOTE="bad outcome (21 (72.4%) vs 7 (82.5%), p = 0.649) not recorded: no integer denominator gives 7 = 82.5%"
