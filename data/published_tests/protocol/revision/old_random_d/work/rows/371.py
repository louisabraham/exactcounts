Q="the χ2 test or Fisher exact test (expected frequency <10) was used for categorical variables."
QUOTES={f"random_pmc-371-{j}":(Q,"methods") for j in range(1,7)}
N=(1325,1322,1322)
T=[("congestive heart failure",(449,472,363),"<0.001"),("chronic renal disease",(162,215,189),"0.012"),("liver disease",(98,174,266),"<0.001"),("COPD",(190,206,174),"0.207"),("stroke",(183,82,63),"<0.001"),("malignancy",(132,283,389),"<0.001"),("30-day mortality",(224,337,500),"<0.001"),("90-day mortality",(288,448,633),"<0.001")]
NEW=[dict(test_family="contingency_2xk",test_reported=f"chi-square or Fisher exact (expected < 10) (not stated per row), RDW/albumin ratio tertiles <4.915 / 4.915-6.405 / >6.405, {v} yes/no",method_reported="unspecified",
  counts=[list(c),[n-x for n,x in zip(N,c)]],reported_p=p,data_source="table 1, derived: no = group n minus yes",reconstruction_note="no = tertile n (1,325, 1,322, 1,322) minus yes",notes="rows: yes, no; columns: tertiles",method_quote=Q,method_quote_location="methods") for v,c,p in T]
