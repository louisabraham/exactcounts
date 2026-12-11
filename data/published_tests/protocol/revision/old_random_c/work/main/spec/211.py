q="Then the difference of acceptance of wife beating between wives and their husbands was compared with the chi-square test. | Acceptance of wife beating among wives and their husbands was compared using the chi-square test (Table 2)."
QUOTES={f"random_pmc-211-{i}":(q,"methods|results text") for i in range(1,7)}
q3="Prevalence of physical IPV reported by couples was also compared using the chi-square test. | Physical IPV towards wives as reported by wives and their husbands was compared by chi-square test (Table 3)."
D=dict(method_reported="asymptotic",exact_stat="chisq")
NEW=[
 dict(D,test_reported="chi-square test, acceptance of wife beating, wife (accept/not) by husband (accept/not), 717 couples: total acceptance of wife beating",counts=[[371,135],[142,69]],reported_p="0.103",data_source="table 2, exact",notes="rows: wife not accept / wife accept; columns: husband not accept / husband accept; cross-classification of couples (paired)",method_quote=q,method_quote_location="methods|results text"),
 dict(D,test_reported="chi-square test, lifetime physical IPV reported by wife (no/yes) by husband (no/yes), 717 couples",counts=[[569,67],[51,30]],reported_p="<0.001",data_source="table 3, exact",notes="rows: wife no / wife yes; columns: husband no / husband yes; cross-classification of couples (paired)",method_quote=q3,method_quote_location="methods|results text"),
 dict(D,test_reported="chi-square test, past 1 year physical IPV reported by wife (no/yes) by husband (no/yes), 717 couples",counts=[[607,56],[38,16]],reported_p="<0.001",data_source="table 3, exact",notes="rows: wife no / wife yes; columns: husband no / husband yes; cross-classification of couples (paired)",method_quote=q3,method_quote_location="methods|results text"),
]
UNCAP=(6,9,"Table 2 total acceptance, Table 3 lifetime and past-year IPV")
NOTE="The chi-square tests are on couple cross-tables (paired data). The paper does not say if the test is a test of independence or a McNemar-type test. Recorded as tables of independence, as the old rows."
