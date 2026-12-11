M="Cohort characteristics were compared by Black/ non-Black status and by severe liver disease outcome (Yes/No), with two sample t-tests for continuous variables and Chi square tests for categorical variables."
Q=M+" | *Chi square test."
L="methods|table footnote"
QUOTES={f"random_pmc-366-{j}":(Q,L) for j in range(1,7)}
G1=("Black (n = 9,022) vs non-Black (n = 11,806)",9022,11806,1)
G2=("severe liver disease (n = 667) vs no severe liver disease (n = 20,161)",667,20161,2)
def r(G,v,a,b,p,q=Q,l=L,note=""):
    g,n1,n2,t=G
    return dict(test_family="contingency_2xk",test_reported=f"chi-square (Table {t} footnote *), {g}, {v} yes/no",method_reported="asymptotic",exact_stat="chisq",counts=[[a,n1-a],[b,n2-b]],reported_p=p,data_source=f"table {t}, derived: no = group n minus yes",reconstruction_note=f"no = group n ({n1}, {n2}) minus yes",notes=("rows: first group, second group; columns: yes, no. "+note).strip(),method_quote=q,method_quote_location=l)
def r2(G,v,c,p,note=""):
    g,n1,n2,t=G
    return dict(test_family="contingency_2xk",test_reported=f"chi-square (Table {t} footnote *), {g}, {v}",method_reported="asymptotic",exact_stat="chisq",counts=c,reported_p=p,data_source=f"table {t}, exact",notes=note,method_quote=Q,method_quote_location=L)
NEW=[r2(G1,"sex female/male",[[6139,2883],[7331,4475]],"< 0.01*","rows: Black, non-Black; columns: female, male")]
for v,a,b,p in [("unmarried",6671,4842,"< 0.01*"),("poverty status",4000,2556,"< 0.01*"),("remote residence",1035,1669,"< 0.01*"),("smoking history",1391,1038,"< 0.01*"),("hypertension",7186,6791,"< 0.01*"),("diabetes",3940,2201,"< 0.01*"),("hyperlipidemia",5152,6622,"0.14*"),("CVD",3252,3204,"< 0.01*"),("hypothyroidism",1076,2607,"< 0.01*"),("CKD",2486,1393,"< 0.01*"),("alcohol use disorder",1004,892,"< 0.01*")]:
    NEW.append(r(G1,v,a,b,p))
NEW.append(r2(G2,"race Black/non-Black",[[311,356],[8711,11450]],"0.08*","rows: severe, no severe liver disease; columns: Black, non-Black"))
for v,a,b,p in [("chronic liver disease",534,2366,"< 0.01*"),("CLD alcohol",182,954,"< 0.01*"),("CLD MASLD",83,634,"< 0.01*"),("CLD viral",236,517,"< 0.01*"),("CLD other",33,261,"< 0.01*")]:
    NEW.append(r(G2,v,a,b,p))
FN="one p-value is printed on each FIB-4 row; recorded as that level vs the other levels (an interpretation of the layout)"
NEW.append(r(G2,"FIB-4 < 1.3 (vs other levels)",135,13011,"< 0.01*",note=FN))
NEW.append(r(G2,"1.3 <= FIB-4 < 2.67 (vs other levels)",216,5875,"0.01*",note=FN+"; Pearson on this layout gives p = 0.07"))
NEW.append(r(G2,"FIB-4 >= 2.67 (vs other levels)",316,1275,"< 0.01*",note=FN))
NEW.append(r2(G2,"sex female/male",[[319,348],[13151,7010]],"< 0.01*","rows: severe, no severe liver disease; columns: female, male"))
for v,a,b,p in [("married",212,9103,"< 0.01*"),("poverty status",254,6302,"< 0.01*")]:
    NEW.append(r(G2,v,a,b,p))
NEW.append(r(G2,"remote residence",111,2593,"0.04",q=M,l="methods",note="this p has no asterisk; the methods name chi-square for categorical variables"))
for v,a,b,p in [("smoking history",177,2252,"< 0.01*"),("hypertension",555,13422,"< 0.01*"),("diabetes",322,5819,"< 0.01*"),("hyperlipidemia",355,11419,"0.08*"),("CVD",287,6169,"< 0.01*"),("hypothyroidism",106,3577,"0.22*"),("CKD",277,3602,"< 0.01*"),("alcohol use disorder",331,1565,"< 0.01*")]:
    NEW.append(r(G2,v,a,b,p))
