Q="The association between independent categorical variables (e.g., vehicle type and road user category) and outcome variables (e.g., GCS, Marshall’s CT grade, GOSe, and DRS) was assessed using the Chi-square test or Fisher’s exact test if necessary."
QUOTES={"random_pmc-333-1":(Q+" | X2:. Chi-square","methods|table footnote"),"random_pmc-333-2":(Q+" | X2:. Chi-square","methods|table footnote"),"random_pmc-333-3":(Q+" | X2: Chi-square","methods|table footnote")}
for j in (4,5,6): QUOTES[f"random_pmc-333-{j}"]=(Q,"methods")
def r(v,c,p,ds,rn="",note=""):
    return dict(test_family="contingency_2xk",test_reported=f"chi-square or Fisher exact if necessary (not stated per row), motorcycle vs car victims, {v}",method_reported="unspecified",counts=c,reported_p=p,data_source=ds,reconstruction_note=rn,notes=("rows: motorcycle, car; columns: favourable, unfavourable. "+note).strip(),method_quote=Q,method_quote_location="methods")
NEW=[
 r("30-day length of hospital stay favourable/unfavourable",[[44,34],[46,40]],"0.755","rebuilt: a printed cell is a typo; motorcycle unfavourable = row total minus car","motorcycle unfavourable printed '78 (47.6)'; row total 74 minus car 40 gives 34, and 44 + 34 = 78 motorcycle victims"),
 r("30-day mortality status favourable/unfavourable",[[68,9],[76,10]],"1.000","table 4, exact",note="motorcycle cells sum to 77, not 78"),
]
