N=("none","","","","Table 1 prints NS; the methods name only tests for quantitative variables (Mann–Whitney, Kruskal–Wallis, Wilcoxon, Friedman)")
QUOTES={f"random_pmc-325-{j}":N for j in range(1,7)}
def r(v,c,ds="table 1, exact",rn="",note=""):
    return dict(test_family="contingency_2xk",test_reported=f"test not named (methods name only tests for quantitative variables), laser-treated (n = 52) vs control (n = 49), {v}",method_reported="unspecified",counts=c,reported_p="NS",data_source=ds,reconstruction_note=rn,notes=note,method_quote="none",method_quote_location="")
D="table 1, derived: no = group n minus yes"
NEW=[
 r("lesion supplied with stents LAD/RCA/Cx-OM",[[22,9,7],[20,7,7]],note="NS printed on each row; recorded as one 2x3 table"),
 r("myocardial infarction in the past (total) yes/no",[[32,20],[29,20]],D,"no = group n minus yes"),
 r("myocardial infarction in region supplied by dilated artery yes/no",[[29,23],[26,23]],D,"no = group n minus yes"),
 r("myocardial infarction in another region yes/no",[[6,46],[3,46]],D,"no = group n minus yes","footnote: some patients had two infarctions, so this row and the row above overlap"),
]
