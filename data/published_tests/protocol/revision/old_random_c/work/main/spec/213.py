q="We also used descriptive statistics to show responses to survey questions by fragmentation group, making pairwise comparisons using Pearson’s chi-squared test or Fisher’s exact test (if a cell size was < 5). | P-values were calculated using Pearson’s chi-squared test or Fisher’s exact test (if a cell size was less than 5)"
QUOTES={f"random_pmc-213-{i}":(q,"methods|table footnote") for i in range(1,7)}
N=dict(low=701,medium=1543,high=2052)
# item, (low n, %), (medium n, %), (high n, %), p med vs low, p high vs low, denominators (None = group N)
items=[
("doctor's office followed up only sometimes or never on test results",(73,10.4),(135,8.7),(216,10.5),"0.20","> 0.99",None),
("coordination of care rated fair or poor",(25,3.6),(92,6.0),(165,8.0),"0.02","< 0.001",None),
("doctor sometimes or never informed about specialist care",(48,6.8),(109,7.1),(161,7.8),"0.90","0.40",None),
("doctor sometimes or never had medical records at appointment",(21,3.0),(49,3.2),(70,3.4),"0.80","0.60",None),
("any of the seven gaps",(236,33.7),(538,34.9),(776,37.8),"0.60","0.049",None),
("repeated test because the doctor did not have the results (outcome 1)",(14,2.0),(37,2.4),(50,2.4),"0.60","0.50",None),
("medication problem from different prescribers (outcome 2)",(22,3.1),(79,5.1),(93,4.5),"0.04","0.11",None),
("one or more ED visits",(83,11.8),(307,19.9),(446,21.7),"< 0.001","< 0.001",None),
("believes ED visit could have been prevented, among patients with ED visits",(24,28.9),(77,25.1),(114,25.6),"0.50","0.50",(83,307,446)),
("believes ED visit could have been prevented with better communication (outcome 3), among patients who believe it was preventable",(4,16.7),(14,18.2),(24,21.1),"0.90","0.60",(24,77,114)),
("one or more hospital admissions",(72,10.3),(238,15.4),(398,19.4),"0.001","< 0.001",None),
("believes admission could have been prevented, among patients with admissions",(13,18.1),(37,15.5),(42,10.6),"0.60","0.07",(72,238,398)),
("believes admission could have been prevented with better communication (outcome 4), among patients who believe it was preventable",(0,0.0),(7,18.9),(9,21.4),"0.20","0.10",(13,37,42)),
("any of outcomes 1, 2, 3 or 4",(37,5.3),(119,7.7),(162,7.9),"0.04","0.02",None),
]
NEW=[]; bad=[]
for name,lo,me,hi,pm,ph,den in items:
    dl,dm,dh=den if den else (N["low"],N["medium"],N["high"])
    for g,(c,pc),dg,p in [("medium",me,dm,pm),("high",hi,dh,ph)]:
        okg=abs(round(100*c/dg,1)-pc)<0.051; okl=abs(round(100*lo[0]/dl,1)-lo[1])<0.051
        t=[[c,dg-c],[lo[0],dl-lo[0]]]
        small=min(min(r) for r in t)<5
        r=dict(test_family="contingency_2xk",test_reported=f"Pearson's chi-squared test (Fisher if a cell < 5), {name}, {g} vs low fragmentation",
               method_reported="exact" if small else "asymptotic",exact_stat="prob" if small else "chisq",counts=t,reported_p=p,
               method_quote=q,method_quote_location="methods|table footnote",notes=f"rows: {g} / low; columns: yes / no"+("; a cell < 5, so Fisher's exact test by the stated rule" if small else ""))
        dd="denominator = count of the row above (table footnote)" if den else "no = group N minus yes"
        if okg and okl:
            r["data_source"]="table 4, derived (no = denominator minus yes)"; r["reconstruction_note"]=dd+"; percentages match these denominators"
        else:
            r["data_source"]="rebuilt: no = denominator minus yes"; r["reconstruction_note"]=dd+"; printed percentages do not match these denominators exactly (missing answers)"
            bad.append((name,g,okg,okl))
        NEW.append(r)
UNCAP=(6,34,"Table 4: 14 more items x 2 pairwise comparisons")
NOTE="Table 4 sub-items (ED visit or admission could have been prevented) use the count of the row above as denominator (footnote §). Rows with a cell < 5 are recorded as Fisher's exact test (stated rule). Rows whose percentages do not fit the group N are marked rebuilt."
if __name__=="__main__":
    print(bad)
