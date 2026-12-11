q="Proportions were compared with Fisher exact test by using SAS version 9.2 (SAS Institute Inc., Cary, NC, USA)."
QUOTES={f"random_pmc-251-{i}":(q,"methods") for i in range(1,7)}
nt="rows: case farms (n=4) / control farms (n=10); columns: yes / no. Methods: proportions compared with Fisher exact test; no p-value printed, only OR (95% CI)."
rows=[("farms reporting use of sweet feed",3,7,"table 1","false"," Text: 'Farming practices did not differ between case and control farms'."),
("deer contact with skunks",2,4,"table 1","",""),("deer contact with raccoons",2,3,"table 1","",""),("deer contact with foxes",0,1,"table 1","",""),
("self-reported knowledge of rabies basic (reference advanced)",1,9,"table 2","true"," Text: 'Case farms had significantly higher self-reported knowledge about rabies'."),
("farms reporting human rabies vaccination",4,0,"table 2","",""),("farms reporting an animal bite on farm",0,4,"table 2","",""),
("farms reporting an animal scratch on farm",2,5,"table 2","",""),("farms reporting bare skin contact with animal tissue",2,2,"table 2","",""),
("advocated action if exposed: seek medical care",3,7,"table 2","",""),("advocated action if exposed: get rabies vaccination",2,4,"table 2","",""),
("advocated action if exposed: call county health department",1,0,"table 2","",""),("advocated action if exposed: have animal tested for rabies",0,1,"table 2","","")]
NEW=[dict(method_reported="exact",exact_stat="prob",test_reported=f"Fisher exact 2x2, case vs control farms: {n}",counts=[[a,4-a],[b,10-b]],reported_p="",reported_significant=s,
          data_source=f"{t}, derived (no = n minus yes)",notes=nt+e,method_quote=q,method_quote_location="methods") for n,a,b,t,s,e in rows]
UNCAP=(6,19,"Tables 1-2: 13 more proportions; 2 rows with 100% or 0% in both groups (saliva contact, wash with soap) not recorded (one empty column)")
NOTE="No p-value is printed (only OR with 95% CI). reported_significant is set only where the text states the result (sweet feed: farming practices did not differ; knowledge of rabies: significantly higher). Two Table 2 rows (saliva contact 100% vs 100%, wash with soap 0% vs 0%) have one empty column; not recorded."
