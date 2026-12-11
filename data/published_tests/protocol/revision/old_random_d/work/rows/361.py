Q="Pearson's chi-square test was used to determine the difference between the two groups for categorical variables."
QUOTES={f"random_pmc-361-{j}":(Q,"methods") for j in range(1,7)}
def r(v,c,p,note):
    return dict(test_family="contingency_2xk",test_reported=f"Pearson chi-square, tDCS (n = 12) vs control (n = 12), {v}",method_reported="asymptotic",exact_stat="chisq",counts=c,reported_p=p,data_source="table 1, exact",notes=note,method_quote=Q,method_quote_location="methods")
NEW=[r("aphasia type global/mixed/Broca's",[[6,4,2],[6,4,2]],"1.000","rows: tDCS, control; columns: global, mixed, Broca's"),
     r("aphasia severity 0/1/2",[[5,5,2],[6,4,2]],"0.904","rows: tDCS, control; columns: severity 0, 1, 2 (Pearson as stated; an ordinal scale)")]
