P(725,'gerontology (physical activity, survey)','counts',7,7,'Table 1: 7 chi-square tests on categorical variables, daily vs not daily sports; unweighted counts')
q="First, sample characteristics stratified by daily sports activities (dichotomous) were examined (using t-tests and chi square tests, as appropriate).|Comparisons between the two groups (individuals exercising daily; individuals not exercising daily) were done using t-test and chi-square procedures."
n="rows: exercising daily (n=646) / not exercising daily (n=7,111); columns: levels; the table percentages are row percentages of each level"
R("Chi-square test, sex (male/female), daily vs not daily sports",[[301,345],[3508,3603]],"0.18",notes=n,q=q,ql='methods|table footnote')
R("Chi-square test, marital status (single/divorced/widowed vs married), daily vs not daily sports",[[209,436],[2098,4998]],"0.13",notes=n,q=q,ql='methods|table footnote')
R("Chi-square test, income in 4 categories, daily vs not daily sports (2x4)",[[66,286,164,89],[823,3398,1628,878]],"0.17",notes=n,q=q,ql='methods|table footnote')
R("Chi-square test, employment status (employed, retired, other), daily vs not daily sports (2x3)",[[173,427,46],[2670,3786,651]],"<0.001",notes=n,q=q,ql='methods|table footnote')
R("Chi-square test, region (East/West Germany), daily vs not daily sports",[[203,443],[2351,4760]],"0.40",notes=n,q=q,ql='methods|table footnote')
R("Chi-square test, smoking (4 levels), daily vs not daily sports (2x4)",[[40,19,271,309],[1023,287,2577,3168]],"<0.001",notes=n,q=q,ql='methods|table footnote')
R("Chi-square test, frequency of alcohol consumption (6 levels), daily vs not daily sports (2x6)",[[71,146,100,78,167,75],[851,1728,1130,852,1682,787]],"0.76",notes=n,q=q,ql='methods|table footnote')
