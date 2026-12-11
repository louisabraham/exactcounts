Q="The t-test or χ2 test were used to evaluate difference or association between groups."
QUOTES={f"random_pmc-307-{j}":(Q,"methods") for j in range(1,7)}
def r(var,c,p,tab=1,note=""):
    return dict(test_family="contingency_2xk",test_reported=f"chi-square (methods: t-test or chi-square), low-CCI (n = 31) vs high-CCI (n = 29), {var}",method_reported="asymptotic",exact_stat="chisq",counts=c,reported_p=p,data_source=f"table {tab}, exact",notes=note,method_quote=Q,method_quote_location="methods")
NEW=[
 r("transfusion Y/N",[[9,22],[11,18]],"0.586"),
 r("implant nail/DHS",[[31,0],[28,1]],"0.483"),
 r("ASA I/II/III/IV",[[8,0,17,6],[2,1,21,5]],"0.168"),
 r("comorbidity Y/N",[[17,14],[16,13]],"0.979"),
 r("functional result 1 week after operation (no walking / walker / stick / self-walking)",[[9,19,1,2],[8,19,1,1]],"0.955",2,"test not named in Table 2; methods name only t-test or chi-square"),
 r("functional result 2 weeks after operation (no walking / walker / stick / self-walking)",[[4,15,5,7],[1,21,1,6]],"0.140",2,"test not named in Table 2; methods name only t-test or chi-square"),
]
