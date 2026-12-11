T1="Group comparisons were made using the Kruskal–Wallis rank sum test, or Pearson’s Χ2 test. | ∗Kruskal-Wallis rank sum test; Pearson’s Χ2 test."
T4="The Kruskal–Wallis rank sum test, one-way ANOVA test, or Fischer’s exact test were performed to compare clinical and demographical variables between groups. | Group comparisons were made using the Kruskal–Wallis rank sum test, Fisher’s exact test, or Pearson’s Χ2 test."
QUOTES={
 "random_pmc-301-1":(T1,"table footnote"),
 "random_pmc-301-2":(T1,"table footnote"),
 "random_pmc-301-3":(T1,"table footnote"),
 "random_pmc-301-4":(T1,"table footnote"),
 "random_pmc-301-5":(T1,"table footnote"),
 "random_pmc-301-6":(T4,"methods|table footnote"),
}
S=dict(test_family="contingency_2xk",method_reported="unspecified",data_source="table 4, derived: no = denominator minus yes",reconstruction_note="counts printed as x/n",method_quote=T4,method_quote_location="methods|table footnote")
NEW=[
 dict(S,test_reported="Fisher exact or Pearson chi-square (Table 4 footnote names Kruskal-Wallis, Fisher, Pearson; not stated per row), steatosis at last follow-up (yes/no) vs 5 diabetes clusters",
      counts=[[21,77,39,145,49],[26,47,13,43,37]],reported_p="<0.001",notes="rows: steatosis yes / no; columns: SAID, SIDD, SIRD, MOD, MARD. SIRD printed 39/52 (76%); 39/52 is 75%"),
 dict(S,test_reported="Fisher exact or Pearson chi-square (Table 4 footnote names Kruskal-Wallis, Fisher, Pearson; not stated per row), definite NASH (yes/no) vs 5 diabetes clusters",
      counts=[[0,7,3,15,2],[3,24,15,34,21]],reported_p="0.3",notes="rows: definite NASH yes / no; columns: SAID, SIDD, SIRD, MOD, MARD"),
]
