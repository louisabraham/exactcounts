Q="χ2 test, or Fisher's exact test when sample sizes were smaller than five in one cell, was used for categorical variables | *χ2 test or Fisher's exact test was used as appropriate for categorical variables, and t test was used for continuous variables."
L="methods|table footnote"
QUOTES={f"random_pmc-312-{j}":(Q,L) for j in range(1,7)}
def r(var,c,p,ds,rn="",note=""):
    return dict(test_family="contingency_2xk",test_reported=f"chi-square or Fisher exact as appropriate (not stated per row), no history (n = 437) vs history of induced abortion (n = 119), {var}",method_reported="unspecified",counts=c,reported_p=p,data_source=ds,reconstruction_note=rn,notes=("rows: no history, history; columns: yes, no. "+note).strip(),method_quote=Q,method_quote_location=L)
RB="table 2, rebuilt: denominator from percentage"
NEW=[
 r("always used condom with commercial partners past 3 months yes/no",[[73,20],[27,7]],"0.91",RB,"denominators 93 and 34: the only integers that give 78.5% and 79.4% (total 100/127 = 78.7%)"),
 r("clients who requested not to use a condom past 3 months yes/no",[[11,79],[10,26]],"0.03",RB,"denominators 90 and 36: the only integers that give 12.2% and 27.8% (total 21/126 = 16.7%)"),
 r("able to find a condom when needed past 3 months yes/no",[[321,115],[104,14]],"0.002",RB,"denominators 436 and 118: the only integers that give 73.6% and 88.1%","total printed 426, but 321 + 104 = 425"),
 r("currently using a contraceptive method yes/no",[[186,248],[66,53]],"0.04",RB,"denominators 434 and 119: the only integers that give 42.9% and 55.5% (total 252/553 = 45.6%)"),
 dict(r("type of contraceptive method (pills, condom, injection, other)",[[46,82,17,40],[18,24,5,18]],"0.41","table 2, exact"),notes="rows: no history, history; columns: pills, condom, injection, other. Total column 59 for other, but 40 + 18 = 58"),
 r("pregnant during the time working as a FEW (among the 402 ever pregnant) yes/no",[[19,264],[117,2]],"<0.001","table 2, derived: no = denominator minus yes","denominators 283 and 119 (ever pregnant, same table); 19/283 = 6.7% and 117/119 = 98.3% as printed"),
]
UNC_NOTE="commercial partners past 3 months (89 (20.6) vs 35 (29.7), p = 0.04) not recorded: the denominator of the no-history group is 432 or 433 (not unique)"
