q="The participants’ demographic and work-related variables were compared between the burnout and non-burnout groups using the chi-square and independent sample T tests."
QUOTES={f"random_pmc-245-{i}":(q,"methods") for i in range(1,7)}
D=dict(method_reported="asymptotic",exact_stat="chisq",method_quote=q,method_quote_location="methods",data_source="table 1, exact")
nt="rows: non-burnout / burnout; header n (282 / 424) does not match the column sums (1068 / 2131)"
NEW=[dict(D,test_reported="Pearson chi-square, non-burnout (n=1068) vs burnout (n=2131) teachers, teacher in charge of class (yes / no)",counts=[[525,543],[1064,1067]],reported_statistic="X2=0.170",reported_p="0.68",notes=nt),
 dict(D,test_reported="Pearson chi-square, non-burnout (n=1068) vs burnout (n=2131) teachers, professional title (junior / intermediate / senior)",counts=[[417,529,122],[726,1146,259]],reported_statistic="X2=7.699",reported_p="0.021",notes=nt),
 dict(D,test_reported="Pearson chi-square, non-burnout (n=1068) vs burnout (n=2131) teachers, BMI (<18.5 / 18.5-24 / >24)",counts=[[91,618,359],[175,1158,798]],reported_statistic="X2=4.563",reported_p="0.102",notes=nt),
 dict(D,test_reported="Pearson chi-square, non-burnout (n=1068) vs burnout (n=2131) teachers, age (<30 / 30-40 / >40)",counts=[[218,408,442],[364,1008,759]],reported_statistic="X2=23.953",reported_p="<0.001",notes=nt),
 dict(D,test_reported="Pearson chi-square, non-burnout (n=1068) vs burnout (n=2131) teachers, years of teaching (<6 / 6-10 / 11-20 / >20)",counts=[[212,132,281,443],[374,298,724,735]],reported_statistic="X2=26.188",reported_p="<0.001",notes=nt)]
UNCAP=(6,11,"Table 1: 5 more chi-square tests")
