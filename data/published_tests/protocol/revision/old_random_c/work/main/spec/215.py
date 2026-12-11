q="A student’s unpaired two-sided t-test was used for continuous variables and the Chi-square test was used for analysis of one discrete variable."
QUOTES={f"random_pmc-215-{i}":(q,"methods") for i in range(1,7)}
D=dict(method_reported="asymptotic",exact_stat="chisq",method_quote=q,method_quote_location="methods")
def t1(name,a,b,p):
    return dict(D,test_reported=f"chi-square test, {name}, active (n=117) vs placebo (n=98)",counts=[[a,117-a],[b,98-b]],reported_p=p,data_source="table 1, derived (no = group n minus yes)",notes="rows: active / placebo; columns: yes / no; placebo percentages in Table 1 do not match n=98 (they seem divided by 117)")
NEW=[t1("NYHA class III",17,10,"0.34"),t1("ACE inhibitors",16,14,"0.90"),t1("beta blockers",42,33,"0.73"),
     t1("diuretics",37,33,"0.87"),t1("statins",27,18,"0.40"),t1("EF < 40%",7,4,"0.53"),
     dict(D,test_reported="chi-square test, participants in Q4 of IGFBP-1 at baseline, active (29/117) vs placebo (24/98)",counts=[[29,88],[24,74]],reported_p="0.96",data_source="results text, derived (no = group n minus yes)",notes="rows: active / placebo; columns: Q4 / not Q4; test not named in this sentence, methods name chi-square for discrete variables"),
     dict(D,test_reported="chi-square test, participants in Q4 of IGFBP-1 after the intervention, active (36/117) vs placebo (16/98)",counts=[[36,81],[16,82]],reported_statistic="X2=6.07",reported_p="0.014",data_source="results text, derived (no = group n minus yes)",notes="rows: active / placebo; columns: Q4 / not Q4",method_quote=q+" | (16/98 versus 36/117; χ2 = 6.07; P = 0.014)",method_quote_location="methods|results text"),
]
UNCAP=(6,14,"Table 1: 6 more baseline tests (NYHA IV, unclassified NYHA, ARB and digitalis have no P); text: 2 tests on IGFBP-1 Q4. Old count 16 included rows without a printed P.")
