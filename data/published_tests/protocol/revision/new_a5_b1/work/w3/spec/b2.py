Q="Continuous variables were compared using analysis of variance or the Kruskal-Wallis test, as appropriate for their distribution, and categorical variables were compared using the chi-square test."
BASE=dict(field="medicine (cardiology, epidemiology)",doi="10.1016/j.jacasi.2026.03.036",citation="He et al. 2026",journal="JACC Asia",year="2026",test_family="contingency_2xk",software_reported="SAS 9.4; R 3.6.0",method_reported="asymptotic",exact_stat="chisq",method_quote=Q,method_quote_location="methods",reported_p="<0.0001",data_source="table 1, derived: n minus yes")
n=[16105,16102,16105,16104]
def row(name,y,extra=""):
    return dict(test_reported=f"Chi-square test, {name}, AIP quartiles Q1-Q4 (2x4)",counts=[y,[a-b for a,b in zip(n,y)]],notes="rows: "+name+" yes / no (derived from quartile n = 16,105, 16,102, 16,105, 16,104); columns: Q1, Q2, Q3, Q4"+extra)
R=[row("men",[9831,12066,13312,14581]),row("hypertension",[2149,3267,4056,5582]),row("diabetes",[231,319,544,1042]),
row("never smoker",[10886,10163,9158,7880],"; the test can be on all smoking categories (only never smoker printed)"),
row("never drinker",[9971,9278,8617,7438],"; the test can be on all drinking categories (only never drinker printed); Q2 9,278 printed with 60.40%, which does not fit n = 16,102")]
