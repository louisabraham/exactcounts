Q="Statistical differences in patient characteristics based on treatment patterns were analyzed using chi-square tests or Fisher’s exact test for categorical measures."
QUOTES={f"random_pmc-303-{j}":(Q,"methods") for j in range(1,7)}
G="5 treatment groups (SM only, SM+EBR, SM+DBR, SM+BS, BLT only)"
def r(pop,var,c,p,tab,fam="contingency_2xk",note=""):
    return dict(test_family=fam,test_reported=f"chi-square or Fisher exact (not stated per row), {pop}, {var} vs {G}",method_reported="unspecified",counts=c,reported_p=p,data_source=f"table {tab}, exact",notes=note,method_quote=Q,method_quote_location="methods")
A="EGFR/ALK-negative patients"; P="EGFR/ALK-positive patients"
NEW=[
 r(A,"neurological symptoms yes / no",[[39,166,14,43,18],[199,90,49,8,6]],"<0.001",2),
 r(A,"extracranial metastases yes / no",[[160,129,37,7,10],[78,127,26,44,14]],"<0.001",2),
 r(A,"Lung-molGPA 0-2 / 2.5-3",[[173,156,42,16,18],[65,100,21,35,6]],"<0.001",2),
 r(P,"age <65 / >=65",[[138,79,37,21,4],[24,11,1,6,1]],"0.106",3),
 r(P,"gender male / female",[[70,45,21,10,1],[92,45,17,17,4]],"0.345",3),
 r(P,"smoking never / former-current",[[125,57,25,24,5],[37,33,13,3,0]],"0.019",3),
 r(P,"KPS >70 / <=70",[[155,88,38,26,4],[7,2,0,1,1]],"0.212",3),
 r(P,"histology adenocarcinoma / non-adenocarcinoma",[[156,86,37,24,4],[6,4,1,3,1]],"0.166",3),
 r(P,"number of brain metastases 1 / 2-4 / >4",[[48,18,7,14,1],[41,16,14,7,0],[73,56,17,6,4]],"0.003",3,"contingency_rxc"),
 r(P,"neurological symptoms no / yes",[[25,40,9,24,4],[137,50,29,3,1]],"<0.001",3,note="the printed No / Yes labels look reversed against Table 2 (SM+BS: 24 no, 3 yes); copied as printed"),
 r(P,"extracranial metastases yes / no",[[106,52,28,20,2],[56,38,10,7,3]],"0.225",3),
 r(P,"gene status EGFR mutation / ALK rearrangement",[[154,82,34,22,3],[8,8,4,5,2]],"0.015",3),
 r(P,"Lung-molGPA 0-2 / 2.5-4",[[13,11,5,2,2],[149,79,33,25,3]],"0.165",3),
]
