G="NHANES vs TBIMS (propensity-matched cohorts)"
N="test not named (methods name only mixed-effect logistic regression for the outcomes and chi-square for the causes of death); propensity-matched pairs (1:1, n=4690 each) tested as independent groups (interpretation)"
ROWS=[
 dict(var="sex (female/male)",groups=G,shape="2x2",counts=[[1641,3049],[1629,3061]],p="0.79",src="table 1, exact",notes="rows: NHANES / TBIMS; columns: female / male; "+N),
 dict(var="race (White, Black, Asian/Pacific Islander, Other)",groups=G,shape="2x4",counts=[[2688,1068,230,704],[2590,1116,233,751]],p="0.22",src="table 1, exact",notes="rows: NHANES / TBIMS; columns: White, Black, Asian/Pacific Islander, Other; "+N),
 dict(var="ethnicity (non-Hispanic/Hispanic)",groups=G,shape="2x2",counts=[[3825,865],[3807,883]],p="0.63",src="table 1, exact",notes="rows: NHANES / TBIMS; columns: non-Hispanic / Hispanic; "+N),
 dict(var="education (completed high school / less than high school)",groups=G,shape="2x2",counts=[[3642,1048],[3587,1103]],p="0.18",src="table 1, exact",notes="rows: NHANES / TBIMS; columns: completed high school / less than high school; "+N),
 dict(var="current cigarette smoker yes/no",groups=G,shape="2x2",counts=[[1845,2845],[1934,2756]],p="0.061",src="table 1, derived (no = group n minus yes)",notes="rows: NHANES / TBIMS; columns: smoker yes / no (derived 4690 minus yes); "+N),
]
