import json,re
m="The distribution of subjects across tertiles of dietary patterns in terms of categorical variables was examined using the Chi-square test."
q2=m+" | P-value obtained from chi-square analysis for categorical variables and analysis of variance (ANOVA) for continuous variables"
q4=m+" | P-value obtained from chi-square analysis"
QUOTES={f"random_pmc-290-{i}":(q2,"methods|table footnote") for i in range(1,7)}
d=json.load(open("/Users/louis/code/fast-multinomial/data/published_tests/protocol/revision/old_random_c/work/main/290_cells.json"))
N=[87,88,87]; pats=["healthy","traditional","Western"]
NEW=[]
for r in d["t2"][2:]:
    name=r[0][0].lower()+r[0][1:]
    for k,pat in enumerate(pats):
        cells=r[1+4*k:4+4*k]; p=r[4+4*k]
        a=[int(re.match(r"\d+",c).group()) for c in cells]
        NEW.append(dict(method_reported="asymptotic",exact_stat="chisq",test_reported=f"chi-square, {name} (yes/no) across tertiles of {pat} dietary pattern",
            counts=[a,[N[i]-a[i] for i in range(3)]],reported_p=p,data_source="Table 2, derived (tertile size minus count)",notes="columns: tertiles T1 / T2 / T3 (n = 87, 88, 87)",
            method_quote=q2,method_quote_location="methods|table footnote"))
for b in d["t4"]:
    for k,pat in enumerate(pats):
        c=[[int(re.match(r"\d+",r[1+4*k+i]).group()) for i in range(3)] for r in b["rows"]]
        NEW.append(dict(test_family="contingency_rxc",method_reported="asymptotic",exact_stat="chisq",test_reported=f"chi-square, {b['name'].lower()} category (5 levels) across tertiles of {pat} dietary pattern",
            counts=c,reported_p=b["p"][k],data_source="Table 4, exact",notes="rows: normal / mild / moderate / severe / extremely severe; columns: tertiles T1 / T2 / T3 (n = 87, 88, 87)",
            method_quote=q4,method_quote_location="methods|table footnote"))
UNCAP=(6,45,"Table 2: 30 more (smoker and 9 medications x 3 patterns); Table 4: 9 tests (3 scales x 3 patterns). Table 3 (9 tests across mental health categories) not recorded: only 3 of 5 categories are printed and the group sizes are not given")
NOTE="Table 3 prints only the normal, moderate and extremely severe columns, without group sizes. The test can use all 5 categories. Its 9 tests are not recorded. Table 2: several printed p-values do not fit Pearson on the printed counts (see second check of old rows)."
