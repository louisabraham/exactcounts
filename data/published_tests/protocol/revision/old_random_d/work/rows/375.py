Q="Differences between participants with and without AR progression were tested with either the Mann–Whitney U test or chi-square test."
QUOTES={f"random_pmc-375-{j}":(Q,"methods") for j in range(1,7)}
T=[("coronary involvement",3,2,"0.286"),("diabetes mellitus",0,1,"0.434"),("smoking history",1,4,"0.399"),("alcohol intake history",0,3,"0.170"),("BMI >24 kg/m2",10,17,"0.950"),("aortic root dilation",5,4,"0.238")]
T2=[("Kerr score >=2",27,40,"0.217"),("prednisone",28,44,"0.399"),("cyclophosphamide",13,18,"0.525"),("leflunomide",15,14,"0.048"),("mycophenolate mofetil",6,2,"0.021"),("methotrexate",6,5,"0.212"),("early treatment remission",22,45,"0.024")]
def r(v,a,b,p):
    return dict(test_family="contingency_2xk",test_reported=f"chi-square (methods: Mann-Whitney or chi-square), AR progression (n = 29) vs non-progression (n = 48), {v} yes/no",method_reported="asymptotic",exact_stat="chisq",counts=[[a,29-a],[b,48-b]],reported_p=p,data_source="table 1, derived: no = group n minus yes",reconstruction_note="no = group n (29, 48) minus yes",notes="rows: progression, non-progression; columns: yes, no",method_quote=Q,method_quote_location="methods")
NEW=[r(*x) for x in T]
NEW.append(dict(test_family="contingency_2xk",test_reported="chi-square (methods: Mann-Whitney or chi-square), AR progression (n = 29) vs non-progression (n = 48), Numano classification I / IIB / III / IV / V",method_reported="asymptotic",exact_stat="chisq",counts=[[4,3,2,4,16],[9,7,2,3,27]],reported_p="0.753",data_source="table 1, exact",notes="rows: progression, non-progression; columns: Numano I, IIB, III, IV, V; class IIA is 0 in both groups and dropped",method_quote=Q,method_quote_location="methods"))
NEW+=[r(*x) for x in T2]
