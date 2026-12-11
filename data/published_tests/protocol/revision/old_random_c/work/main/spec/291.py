m="Statistical significance was analyzed using the Pearson's chi-squared test or Fisher exact test for univariate analysis and multiple logistic regression test was used for multivariate analysis."
q1=m+" | The correlation of IHC results with multiple recurrence in univariant by Pearson Xi square and Logistic multivariant regression analysis."
q2=m+" | The correlation of IHC results with malignant transformation in univariant by Pearson Xi square and Logistic multivariant regression analysis."
QUOTES={f"random_pmc-291-{i}":(q1,"methods|table header") for i in range(1,7)}
D=dict(method_reported="asymptotic",exact_stat="chisq")
base="All counts are multiples of 5 (n = 70: 60 IP + 10 SCC); P = Pearson chi-square, pp column = logistic regression"
def t2(mk,c,p,extra=""):
    return dict(D,test_reported=f"Pearson chi-square, {mk} score (0-3) vs malignant transformation",counts=c,reported_p=p,data_source="Table 2, exact",
        notes="rows: malignant transformation no (0) / yes (1); columns: IHC score 0,1,2,3. "+base+extra,method_quote=q2,method_quote_location="methods|table header")
NEW=[dict(D,test_reported="Pearson chi-square, PLUNC score (0-3) vs multiple recurrence",counts=[[10,5,15,20],[0,0,5,5]],reported_p="0.02",data_source="Table 1, exact",
          notes="rows: >3 times surgery no (0) / yes (1); columns: IHC score 0,1,2,3. "+base+"; the Sum column (0, 0, 5, 15) does not fit the cells; group 1 sums to 10, the other markers give 20",method_quote=q1,method_quote_location="methods|table header"),
 t2("PCNA",[[10,25,25,0],[10,25,25,10]],"0.001","; the PCNA rows look broken: column 1 sums to 70 (it copies the Sum column except score 3); counts copied as printed"),
 t2("Ki-67",[[40,10,10,0],[0,5,0,5]],"0.001"),t2("P53",[[25,5,10,20],[0,5,0,5]],"0.001"),
 t2("P16",[[20,20,20],[5,0,5]],"0.097","; empty score 3 (0, 0) dropped"),t2("P21",[[50,5,5],[5,5,0]],"0.002","; empty score 3 (0, 0) dropped"),
 t2("P27",[[10,15,15,20],[10,0,0,0]],"0.001"),t2("PLUNC",[[10,5,15,30],[0,0,5,5]],"0.224")]
UNCAP=(6,14,"Table 1 PLUNC; Table 2: 7 markers vs malignant transformation")
NOTE="Table 2, PCNA: column 1 (malignant transformation) sums to 70, but only 10 cases had transformation; the cells copy the Sum column. Recorded as printed. Table 1, PLUNC: Sum column does not fit the cells."
