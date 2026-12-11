Q="Pearson’s Chi Square was used to assess the significance of relationship between categorical variables."
QUOTES={f"random_pmc-309-{j}":(Q,"methods") for j in range(1,7)}
def r(var,c,p,tab):
    return dict(test_family="contingency_2xk",test_reported=f"Pearson chi-square, caesarean section vs spontaneous vaginal delivery, {var}",method_reported="asymptotic",exact_stat="chisq",counts=c,reported_p=p,data_source=f"table {tab}, exact",notes="rows: caesarean section, spontaneous vaginal delivery",method_quote=Q,method_quote_location="methods")
NEW=[
 r("maternal weight 50-69 / 70-89 / >=90 kg",[[28,59,38],[43,78,12]],"< 0.001",2),
 r("birth weight (4 classes)",[[3,20,118,12],[3,5,140,6]],"0.005",3),
 r("history of vaginal bleeding yes / no",[[13,147],[2,158]],"0.006",4),
 r("previous caesarean section yes / no",[[80,80],[6,154]],"< 0.001",4),
]
