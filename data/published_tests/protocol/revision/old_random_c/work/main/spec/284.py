m="The chi-square test and Fisher's exact test were used to detect possible differences between categorized risk of fall and sociodemographic variables (age, sex, skin color, marital status, education and occupation)."
qc=m+" | †Chi-square test"; qf=m+" | ‡Fisher's exact test"
QUOTES={"random_pmc-284-1":(qc,"methods|table footnote"),"random_pmc-284-2":(qf,"methods|table footnote"),"random_pmc-284-3":(qf,"methods|table footnote"),
        "random_pmc-284-4":(qf,"methods|table footnote"),"random_pmc-284-5":(qc,"methods|table footnote"),"random_pmc-284-6":(qc,"methods|table footnote")}
def r(name,c,p,fisher):
    return dict(method_reported="exact" if fisher else "asymptotic",exact_stat="prob" if fisher else "chisq",test_reported=("Fisher's exact" if fisher else "chi-square")+f", {name} vs risk of fall (3)",
        counts=c,reported_p=p,data_source="Table 1, exact",notes="columns: low / medium / high risk of fall",
        method_quote=("‡Fisher's exact test" if fisher else "†Chi-square test"),method_quote_location="table footnote")
NEW=[r("pain (no, yes)",[[22,38,32],[44,62,59]],"0.818",False),r("SAH (no, yes)",[[52,59,22],[14,41,69]],"<0.001",False),
     r("diabetes (no, yes)",[[65,94,66],[1,6,25]],"<0.001",True),r("cancer (no, yes)",[[49,48,39],[17,52,52]],"<0.001",False)]
UNCAP=(6,10,"Table 1: pain, SAH, diabetes (Fisher), cancer. The methods sentence names only sociodemographic variables; the quote for these clinical rows is the table footnote.")
