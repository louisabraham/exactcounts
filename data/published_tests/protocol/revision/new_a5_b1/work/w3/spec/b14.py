M="Categorical variables were analyzed using the chi-square (χ²) test or Fisher’s exact test, as appropriate."
BASE=dict(field="medicine (pharmacology, bleeding risk)",doi="10.1038/s41598-026-52178-3",citation="Chen et al. 2026",journal="Sci Rep",year="2026",software_reported="R 4.4.1 (tableone)",method_reported="unspecified",exact_stat="chisq",method_quote=M,method_quote_location="methods",data_source="table 2, exact")
G="rows: no bleeding (n=1093) / bleeding (n=91) in the training cohort; columns: "
V=[("sex",["male","female"],[[333,760],[41,50]],"0.004",""),
("fall risk",["low","moderate","high"],[[42,734,317],[3,54,34]],"0.245",""),
("alcohol frequency",["never","occasional","regular","cessation"],[[905,63,82,43],[69,7,6,9]],"0.048",""),
("smoke frequency",["never","occasional","regular","cessation"],[[895,10,99,89],[69,2,3,17]],"0.002",""),
("pregnancy status",["no","yes"],[[683,410],[73,18]],"< 0.001",""),
("hypertension",["no","yes"],[[779,314],[52,39]],"0.005",""),
("diabetes",["no","yes"],[[949,144],[82,9]],"0.369",""),
("cancer",["no","yes"],[[855,238],[69,22]],"0.595",""),
("cardiac insufficiency",["no","yes"],[[1052,41],[79,12]],"< 0.001",""),
("number of concomitant drugs",["0","1","2","3",">=4"],[[795,234,35,12,17],[57,22,7,2,3]],"0.071",""),
("surgery site",["no","pelvic cavity","abdomen","blood vessel","chest","others"],[[173,546,19,165,169,21],[41,23,3,4,14,6]],"< 0.001",""),
("heparin type",["dalteparin","nadroparin","others"],[[855,199,39],[72,9,10]],"< 0.001","; in Table 2 the dalteparin and nadroparin totals (927, 208) are swapped compared with Table 1 (208, 927); labels copied as printed"),
("duration",["1-3 days","4-7 days","8-14 days",">=15 days"],[[320,736,31,6],[27,57,6,1]],"0.212",""),
("eGFR pre",["G1","G2","G3a","G3b",">=G4"],[[892,161,24,5,11],[57,19,6,7,2]],"< 0.001",""),
("liver function grade",["normal","mild","moderate","severe"],[[957,119,15,2],[73,18,0,0]],"0.053",""),
("indication",["VTE treatment","VTE prevention","atrial fibrillation","ATE treatment","ATE prevention"],[[41,1003,13,2,34],[16,70,3,0,2]],"< 0.001","")]
R=[dict(test_family="contingency_2xk",test_reported=f"Chi-square or Fisher exact test (as appropriate), {v}, no bleeding vs bleeding (2x{len(c)})",counts=k,reported_p=p,notes=G+", ".join(c)+ex) for v,c,k,p,ex in V]
