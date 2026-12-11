P(781,'otorhinolaryngology (COVID-19 anosmia)','counts',10,10,'tables are images (read): Table 1 (3), Table 2 (5), Table 4 (2) Pearson chi-square tests of olfactory dysfunction absent / present; Table 4 ageusia counts do not sum to the printed totals')
q="For the comparison of continuous variables student’s t-test was used, and Pearson’s Chi-square test was used to determine the relationship of categorical variables."
n="rows: olfactory dysfunction absent / present; "
def T(t,a,b,p,s,tab,extra=''):
    R("Pearson chi-square test, olfactory dysfunction absent/present by "+t+(f" (2x{len(a)})" if len(a)>2 else ""),[a,b],p,stat="X2="+s,ds=tab+' (table image), exact',notes=n+extra,q=q,ql='methods')
T("age group (15-39, 40-59, >=60)",[114,231,131],[170,274,102],"0.001","13.582",'table 1',"columns: 15-39, 40-59, >=60 years")
T("gender (female, male)",[159,317],[241,305],"<0.001","12.305",'table 1',"columns: female, male; the text prints x2 = 12.30")
T("nationality (Saudi, non-Saudi)",[236,213],[341,205],"0.019","5.457",'table 1',"columns: Saudi, non-Saudi; the text prints x2 = 5.46; Saudi absent printed 236 (43.5) with total 604: 43.5% of 604 is 263, and 236 + 341 = 577, so 236 can be a typo for 263; copied as printed")
T("neurological disease (no, yes)",[454,22],[516,30],"0.527","0.401",'table 2',"columns: no, yes")
T("neurological symptoms (7 categories)",[129,40,2,1,44,19,241],[66,33,3,2,23,17,402],"<0.001","64.070",'table 2',"columns: no symptoms, headache, dizziness, disturbed consciousness, fatigue, myalgia, multiple symptoms")
T("history of chemotherapy or immunotherapy (present, absent)",[6,470],[8,538],"0.779","0.079",'table 2',"columns: present, absent")
T("history of head and neck radiotherapy (present, absent)",[20,456],[24,522],"0.879","0.023",'table 2',"columns: present, absent; the printed totals (44, 879) do not sum to 1022")
T("diabetes mellitus (present, absent)",[184,292],[159,387],"0.001","10.368",'table 2',"columns: present, absent")
T("ageusia (present, absent)",[50,423],[309,25],"<0.001","589.51",'table 4',"columns: ageusia present, absent; the printed totals (525, 497) do not fit the cells (359, 448); copied as printed")
T("abdominal pain and diarrhea (present, absent)",[37,439],[103,443],"<0.001","26.462",'table 4',"columns: present, absent")
