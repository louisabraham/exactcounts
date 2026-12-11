q="In a univariate analysis, Pearson chi-square test or Fisher’s exact test were used to evaluate the categorical data – BMI categories, Mallampati score, ASA score, the incidences of sleep apnea, and difficult intubation."
QUOTES={"random_pmc-221-1":(q+" | P-value for chi-square test is <0.0001, implying that BMI and difficult intubation are highly correlated.","methods|table footnote")}
for i in range(2,7): QUOTES[f"random_pmc-221-{i}"]=(q,"methods","","","the quote names two tests; old value asymptotic kept" + (" (Table 3 p-values match Pearson without correction)" if i==6 else ""))
D=dict(method_reported="asymptotic",exact_stat="chisq",method_quote=q,method_quote_location="methods")
def t3(name,a,b,c,d,p):
    return dict(D,test_reported=f"Pearson chi-square or Fisher's exact test, difficult intubation male vs female, {name} BMI",counts=[[a,b],[c,d]],reported_p=p,data_source="table 3, exact",notes="rows: male / female; columns: difficult yes / no; printed p matches Pearson without correction")
NEW=[t3("normal",18,515,18,609,"0.6202"),t3("overweight",32,729,23,582,"0.7064"),t3("obese I",31,351,23,407,"0.1143"),t3("obese II+",39,212,30,580,"<0.0001")]
UNCAP=(6,10,"Table 3: 4 more BMI strata")
NOTE="Methods name 'Pearson chi-square test or Fisher's exact test'. The Table 3 p-values match the Pearson test without correction, so method_reported = asymptotic is kept (old and new rows)."
