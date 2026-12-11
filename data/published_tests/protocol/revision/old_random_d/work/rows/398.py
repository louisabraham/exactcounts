Q="The chi-square test was used for comparing categorical variables between groups."
QUOTES={f"random_pmc-398-{j}":(Q,"methods") for j in range(1,7)}
def r(v,c,p,ds="table 3, derived: no = n minus yes",rn="no = group n (11, 49) minus yes",note="rows: sarcopenic, non-sarcopenic; columns: yes, no"):
    return dict(test_family="contingency_2xk",test_reported=f"chi-square (methods), sarcopenic (n = 11) vs non-sarcopenic (n = 49), {v}",method_reported="asymptotic",exact_stat="chisq",counts=c,reported_p=p,data_source=ds,reconstruction_note=rn,notes=note,method_quote=Q,method_quote_location="methods")
NEW=[r("Ranson score >= 3 yes/no",[[7,4],[26,23]],".739"),r("Glasgow-Imrie score >= 3 yes/no",[[5,6],[7,42]],".033"),r("APACHE-II score >= 8 yes/no",[[4,7],[8,41]],".206"),
 r("BISAP score >= 1 yes/no",[[9,2],[26,23]],".101"),r("Balthazar score >= 5 yes/no",[[2,9],[2,47]],".151"),
 r("Atlanta classification mild-moderate / severe",[[9,2],[49,0]],".031","table 3, exact","","rows: sarcopenic, non-sarcopenic; columns: mild and moderate, severe")]
