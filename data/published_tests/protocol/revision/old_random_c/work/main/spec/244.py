q="The prevalence of khat chewing was presented using 95% CIs, and the Chi-squared test was performed to determine the associations between individual categorical variables and outcome (khat chewing)."
QUOTES={f"random_pmc-244-{i}":(q,"methods") for i in range(1,7)}
D=dict(method_reported="asymptotic",exact_stat="chisq",method_quote=q,method_quote_location="methods")
def prev(name,chew,tot,labels,p):
    return dict(D,test_reported=f"chi-square, khat chewing (yes / no) by {name}",counts=[chew,[t-c for c,t in zip(chew,tot)]],reported_p=p,
        data_source="table 4 chewers, derived (non-chewers = table 1 group n minus chewers)",reconstruction_note="group sizes from Table 1; Table 4 percentages match these sizes",
        notes=f"rows: chewers / non-chewers; columns: {labels}")
NEW=[dict(D,test_reported="chi-square, male vs female, source of khat (6 levels), chewers only",counts=[[1039,188,26,22,29,2],[87,33,4,6,1,2]],reported_p="0.000",data_source="table 3, exact",
          notes="rows: male / female; columns: buy / share with friends / share with parents / share with father / share with mother / other; male 'mother' printed 29 (.2%) but total 3, so 2 is likely; printed value kept"),
     prev("age group",[10,221,784,245,132,25],[55,904,2153,666,359,87],"12-15 (table 1: 10-14) / 15-24 / 25-39 / 40-49 / 50-64 / 65+ years","0.000"),
     prev("mode of living",[624,783],[1804,2453],"rural / urban","0.060"),
     prev("marital status",[384,966,42,30],[1397,2607,164,117],"single / married / divorced / widowed","0.000"),
     prev("working status",[823,556],[2008,2167],"working / not working","0.000")]
UNCAP=(6,11,"Table 3: source of khat; Table 4: 4 prevalence tests with Table 1 denominators. Not recorded: Table 3 'why do you chew' (multiple answers), Table 4 education (Table 1 primary total does not fit), smoking and friends rows (no denominators)")
NOTE="Table 4 gives chewer counts by characteristic. Denominators come from Table 1 for age, mode of living, marital and working status (percentages match). Education is not recorded (Table 1 primary: 440 + 244 = 684, total printed 963). Smoking and friend rows have no denominators. Table 3 'why do you chew khat' has multiple answers (sums > 100%), not recorded. Age group 12-15 in Table 4 is 10-14 in Table 1."
