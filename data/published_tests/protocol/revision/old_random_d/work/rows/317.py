Q="Frequencies and percentages are presented for categorical variables and chi-squared tests compared PH and post-ED groups. | Chi-squared test was used to compare categorical data"
L="methods|table footnote"
QUOTES={f"random_pmc-317-{j}":(Q,L) for j in range(1,7)}
DS="table {t}, derived: no = denominator minus yes (x/N printed)"
def r(v,a,n1,b,n2,p,t,ds=None,rn="",note=""):
    return dict(test_family="contingency_2xk",test_reported=f"chi-squared, previously hospitalised (PH) vs post-ED adults, {v} yes/no",method_reported="asymptotic",exact_stat="chisq",
      counts=[[a,n1-a],[b,n2-b]],reported_p=p,data_source=ds or DS.format(t=t),reconstruction_note=rn,notes=("rows: PH, post-ED; columns: yes, no. "+note).strip(),method_quote=Q,method_quote_location=L)
T1=[("diabetes mellitus",210,772,66,480,"< 0.001"),("hypertension",350,786,121,478,"< 0.001"),("immunocompromised",76,800,17,482,"< 0.001"),("lung disease (any)",151,800,82,482,"0.40"),("mental health disorder (any)",106,800,29,482,"< 0.001"),("positive COVID swab",723,800,285,422,"< 0.001"),("pulmonary embolus",46,756,5,451,"< 0.001")]
T2=[("abdominal pain at follow-up",34,671,19,346,"0.77"),("anorexia at follow-up",34,671,14,346,"0.47"),("anosmia at follow-up",59,671,23,346,"0.23"),
("breathlessness at follow-up",104,628,46,336,"0.24"),
("chest pain at follow-up",51,672,31,346,"0.45"),("chest tightness at follow-up",75,671,40,346,"0.86"),("confusion at follow-up",87,671,33,345,"0.11"),("cough at follow-up",138,623,58,336,"0.07"),("diarrhoea at follow-up",28,671,14,346,"0.92"),("fatigue at follow-up",74,622,27,337,"0.06"),("focal weakness at follow-up",68,672,26,346,"0.17"),("myalgia at follow-up",128,671,59,345,"0.44"),("peripheral oedema at follow-up",67,671,15,346,"0.002"),("sleep quality decrease at follow-up",179,612,93,330,"0.73"),
("any 1 of 14 long-COVID symptoms at follow-up",534,672,242,345,"< 0.001"),("PHQ-2 score >= 2",129,647,65,341,"0.74"),("TSQ score >= 6",38,604,12,345,"0.06"),("feeling back to normal",271,445,163,218,"0.001"),
("any 1 of 4 referrals",156,625,114,350,"0.011"),("respiratory referral",63,619,31,350,"0.51"),("cardiology referral",68,626,32,351,"0.39"),("physiotherapy referral",47,626,50,351,"0.001"),("mental health referral",56,625,53,351,"0.003"),("neurology referral",1,626,0,351,"0.46"),("referral to chronic fatigue services",2,626,0,351,"0.30"),("memory clinic referral",3,626,0,351,"0.20")]
RB="rebuilt: a printed cell is a typo (it disagrees with its percentage); counts from the percentage"
NEW=[r(*x,1) for x in T1]
for x in T2:
    if x[0].startswith("breathlessness"):
        NEW.append(r(*x,2,ds=RB,rn="post-ED printed '13.7% N = 6/336'; 6/336 is 1.8%. 13.7% of 336 is 46 (unique); 46 gives Pearson p = 0.24 as printed, 6 gives p < 0.001"))
    elif x[0].startswith("physiotherapy"):
        NEW.append(r(*x,2,ds=RB,rn="PH printed '7.5% N = 41/626'; 41/626 is 6.5%. 7.5% of 626 is 47 (unique); 47 gives Pearson p = 0.0007 (Yates 0.001), 41 gives p = 0.00007"))
    else: NEW.append(r(*x,2))
NEW.append(dict(test_family="contingency_2xk",test_reported="chi-squared, previously hospitalised (PH) vs post-ED adults, back to work yes / no / not applicable",method_reported="asymptotic",exact_stat="chisq",counts=[[190,154,303],[155,69,112]],reported_p="< 0.001",data_source="table 2, exact",notes="rows: PH, post-ED; columns: yes, no, not applicable",method_quote=Q,method_quote_location=L))
NEW.append(dict(test_family="contingency_2xk",test_reported="chi-squared, previously hospitalised (PH) vs post-ED adults, chest X-ray result normal / significantly improved / other",method_reported="asymptotic",exact_stat="chisq",counts=[[399,120,69],[201,40,12]],reported_p="< 0.001",data_source="table 2, derived: other = denominator minus normal minus improved",reconstruction_note="only normal and significantly improved are printed (x/588, x/253); the third column is the rest of the denominator",notes="rows: PH, post-ED; columns: normal, significantly improved, other (not printed). The layout of the paper test is not stated; it can also be normal vs not normal",method_quote=Q,method_quote_location=L))
