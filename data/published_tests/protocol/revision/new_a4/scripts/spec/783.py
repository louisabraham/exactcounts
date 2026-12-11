P(783,'nephrology (cardiorenal syndrome)','no_counts',36,0,'Tables 2-4: chi-square tests by survival, dialysis and recovery (12 categorical variables each); only percentages printed and the group sizes are not stated (denominators vary with missing data); sizes rows with n = 95')
q="Comparisons between two groups were performed with the chi square test for categorial data."
nt="only percentages printed; group sizes not stated; n = 95 (all patients)"
Z("Chi-square tests, 11 binary variables (gender, vasopressors, ventilation, hypertension, diabetes, obesity, CHF, CAD, COPD, hyperuricemia, cancer), survivors vs non-survivors (Table 2)",2,2,95,ntss=11,q=q,ql='methods',notes=nt)
Z("Chi-square test, AKIN stage (1/2/3), survivors vs non-survivors (Table 2)",3,2,95,q=q,ql='methods',notes=nt)
Z("Chi-square tests, 11 binary variables, dialysis vs no dialysis (Table 3)",2,2,95,ntss=11,q=q,ql='methods',notes=nt)
Z("Chi-square test, AKIN stage (1/2/3), dialysis vs no dialysis (Table 3)",3,2,95,q=q,ql='methods',notes=nt)
Z("Chi-square tests, 11 binary variables, no / incomplete / complete recovery of kidney function (Table 4)",3,2,95,ntss=11,q=q,ql='methods',notes=nt+"; the methods name the chi-square test for two groups; Table 4 has three groups")
Z("Chi-square test, AKIN stage (1/2/3) by recovery group (3 groups) (Table 4)",3,3,95,fam='contingency_rxc',q=q,ql='methods',notes=nt)
