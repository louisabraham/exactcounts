M="Differences between the groups were investigated using Student's t-test or the Mann-Whitney test, and Pearson x2 test."
Q2=M+" | Pearson chi-squared test used."
Q3=M+" | Pearson chi-square test;"
QUOTES={f"random_pmc-334-{j}":(Q2,"methods|table footnote") for j in range(1,7)}
def r(v,c,p,tab,ds,q):
    return dict(test_family="contingency_2xk",test_reported=f"Pearson chi-square (methods{', Table 3 footnote a' if tab==3 else ''}), TACI vs PACI vs POCI vs LACI stroke subtypes, {v}",method_reported="asymptotic",exact_stat="chisq",counts=c,reported_p=p,data_source=ds,reconstruction_note="no = group n (17, 47, 20, 11) minus yes" if "derived" in ds else "",notes="rows: yes (or first level), no; columns: TACI, PACI, POCI, LACI",method_quote=q,method_quote_location="methods|table footnote")
D2="table 2, derived: no = group n minus yes"; D3="table 3, derived: no = group n minus yes"
NEW=[
 r("chronic pulmonary disease yes/no",[[7,15,3,1],[10,32,17,10]],"0.112",2,D2,Q2),
 r("stroke time <48 hours / >48 hours",[[13,24,15,4],[4,23,5,7]],"0.045",3,"table 3, exact",Q3),
 r("in-hospital mortality yes/no",[[9,12,4,3],[8,35,16,8]],"0.125",3,D3,Q3),
 r("overall mortality yes/no",[[11,14,6,3],[6,33,14,8]],"0.056",3,D3,Q3),
]
