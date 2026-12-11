import json,sys
Q="We conducted Mann-Whitney U-test for numerical variables and implemented the chi-squared test and Fisher’s exact test for categorical variables."
base=dict(field="spine surgery (lumbar disc herniation)",doi=sys.argv[1],citation=sys.argv[2],journal=sys.argv[3],year=sys.argv[4],software_reported="not stated",method_reported="unspecified",exact_stat="chisq",test_family="contingency_2xk",method_quote=Q,method_quote_location="methods",data_source="table 1, exact")
rows=[]
for name,a,b,p in [("smoking (absent, present)",[29,9],[80,8],"0.055"),("alcohol (absent, present)",[29,9],[74,14],"0.432"),("DM (absent, present)",[28,10],[71,17],"0.521"),("HTN (absent, present)",[19,19],[58,30],"0.138"),("CVA (absent, present)",[35,3],[82,6],"1.000"),("disc level (L2/3, L3/4, L4/5, L5/S1)",[3,2,19,18],[5,11,49,25],"0.200")]:
    r=dict(base); r.update(test_reported=f"Chi-squared test or Fisher's exact test, {name}, recurrence vs non-recurrence (2x{len(a)})",counts=[a,b],reported_p=p,notes="rows: recurrence (n=38) / non-recurrence (n=88); columns: levels"+("; recurrence column sums to 42, not 38 (as printed)" if len(a)==4 else "")); rows.append(r)
for i,r in enumerate(rows,1): r["id"]=f"random_pmc-b45-{i}"
json.dump(rows,open("work/w4/json/r45.json","w"),ensure_ascii=False,indent=0)
