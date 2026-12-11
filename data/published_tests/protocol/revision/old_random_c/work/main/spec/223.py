import json,os
q="Additionally, a Pearson’s Chi-squared test (with Yates’ continuity correction if needed) was used to check whether the numbers of inefficient (i.e. efficiency below 1) and efficient (i.e. efficiency greater than or equal to 1) hospitals differ among groups."
QUOTES={f"random_pmc-223-{i}":(q,"methods") for i in range(1,7)}
sub={4:"general approach",5:"detailed approach, hospitals with an ICU",6:"detailed approach, hospitals without an ED",7:"detailed approach, public hospitals",
     8:"traditional approach, all hospitals",9:"traditional approach, commercialized hospitals",10:"traditional approach, public hospitals",
     11:"traditional approach, hospitals with an ED",12:"traditional approach, hospitals without an ED",13:"traditional approach, hospitals with an ICU"}
fac={"Form of ownership":"form of ownership","ICU":"ICU","ED":"ED"}
cells=json.load(open("/Users/louis/code/fast-multinomial/data/published_tests/protocol/revision/old_random_c/work/main/223_cells.json"))
NEW=[]
for x in cells[6:]:
    g1,g2=x["groups"]
    NEW.append(dict(method_reported="asymptotic",exact_stat="chisq",
        test_reported=f"Pearson's chi-squared test (Yates correction if needed), efficient vs inefficient hospitals by {fac[x['block']]}, {x['year']}, {sub[x['table']]}",
        counts=x["counts"],reported_statistic=f"X2={x['stat']}",reported_p=x["p"],data_source=f"table {x['table']}, exact",
        notes=f"rows: {g1.lower()} / {g2.lower()}; columns: efficient / inefficient; Yates use per test not stated",method_quote=q,method_quote_location="methods"))
UNCAP=(6,80,"Tables 4-13: 80 chi-square tests (factor x year x subgroup)")
NOTE="Tables 4-13: 80 chi-square tests on efficient / inefficient counts. Several tests print statistic 0 and p = 1 (Yates correction on small tables). New rows include the printed statistic; old rows 1-6 do not."
