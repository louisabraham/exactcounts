Q="We compared the medians and percentages between the VV-ECMO and no VV-ECMO groups with rank sum and chi square tests, respectively. | * p < 0.05 ECMO vs. no ECMO."
L="methods|table footnote"
QUOTES={f"random_pmc-363-{j}":(Q,L) for j in range(1,7)}
def r(v,a,b,star,ds="table 1, derived: no = n minus yes",rn="no = group n (13, 18) minus yes",note=""):
    d=dict(test_family="contingency_2xk",test_reported=f"chi-square (methods: percentages compared with chi-square), VV-ECMO (n = 13) vs no ECMO (n = 18), {v} yes/no",method_reported="asymptotic",exact_stat="chisq",counts=[[a,13-a],[b,18-b]],data_source=ds,reconstruction_note=rn,method_quote=Q,method_quote_location=L)
    if star: d.update(reported_p="<0.05 (asterisk)",reported_significant="true",notes=("rows: ECMO, no ECMO; columns: yes, no. Footnote: * = p < 0.05; this row has a star. "+note).strip())
    else: d.update(reported_p="",reported_significant="false",notes=("rows: ECMO, no ECMO; columns: yes, no. No p printed; footnote: * = p < 0.05; this row has no star. "+note).strip())
    return d
NEW=[r("lung recruitment maneuvers",12,7,True),r("prone position",11,12,False),r("inhaled nitric oxide",3,1,False),r("antivirals",9,3,True),
 r("steroids",8,2,True,"rebuilt: the two group cells are swapped; counts follow the printed percentages","printed 'ECMO 2 (11) | no ECMO 8 (61)'; 2/13 is 15% and 8/18 is 44%, but 8/13 = 61% and 2/18 = 11%: the counts are in the wrong columns. Recorded ECMO 8, no ECMO 2"),
 r("tocilizumab",6,10,False),r("steroids and tocilizumab",5,1,False),r("VAP",4,7,False),r("BSI",1,0,False),r("VAP and BSI",5,2,True),r("septic shock",7,5,False),r("ICU mortality",11,9,True)]
