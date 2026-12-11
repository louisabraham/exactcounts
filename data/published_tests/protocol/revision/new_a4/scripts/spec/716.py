P(716,'medicine (COVID-19, quality of life)','counts',13,13,'Table 1 completers vs first survey only (8 chi-square); Table 2 first vs second survey (5 chi-square on the same 56 participants)')
q1="First, the differences between participants who fully participated in this study and those who only participated in the first survey were analyzed using independent t-tests or chi-square tests, depending on whether the data were continuous or categorical."
n1="rows: completed all surveys (n=56) / first survey only (n=40)"
R("Chi-square test, last quarantine facility (hospital/hotel), completers vs first survey only",[[22,34],[20,20]],"0.403",stat="X2=0.69",notes=n1,q=q1,ql='methods')
R("Chi-square test, sex, completers vs first survey only",[[29,27],[23,17]],"0.729",stat="X2=0.11",notes=n1,q=q1,ql='methods')
R("Chi-square test, number of chronic diseases (0, 1, 2+), completers vs first survey only (2x3)",[[39,9,8],[23,12,5]],"0.264",stat="X2=2.65",notes=n1,q=q1,ql='methods')
R("Chi-square test, number of COVID-19 symptoms (0, 1, 2+), completers vs first survey only (2x3)",[[21,20,15],[20,11,9]],"0.469",stat="X2=1.51",notes=n1,q=q1,ql='methods')
R("Chi-square test, hospitalized during quarantine, completers vs first survey only",[[31,25],[19,21]],"0.580",stat="X2=0.30",notes=n1,q=q1,ql='methods')
R("Chi-square test, admitted to ICU, completers vs first survey only",[[49,7],[32,8]],"0.476",stat="X2=0.50",notes=n1,q=q1,ql='methods')
R("Chi-square test, tracheal intubation, completers vs first survey only",[[53,3],[33,7]],"0.113",stat="X2=2.50",notes=n1,q=q1,ql='methods')
R("Chi-square test, CAT normal/abnormal, completers vs first survey only",[[42,14],[34,6]],"0.350",stat="X2=0.87",notes=n1,q=q1,ql='methods')
q2="Second, changes in the participants’ variables and outcomes between the first and second surveys were analyzed using paired t-tests or chi-square tests, depending on whether the variables were continuous or categorical.|Analysis using the chi-square test"
n2="rows: first survey / second survey; paired data (same 56 participants), the paper used a chi-square test as for independent groups"
R("Chi-square test, number of COVID-19 symptoms (0, 1, 2+), first vs second survey (2x3)",[[21,20,15],[36,12,8]],"0.017",stat="X2=8.07",ds='table 2, exact',notes=n2,q=q2,ql='methods|table footnote')
R("Chi-square test, CAT normal/abnormal, first vs second survey",[[42,14],[47,9]],"0.349",stat="X2=0.87",ds='table 2, exact',notes=n2,q=q2,ql='methods|table footnote')
R("Chi-square test, DASS-21 depression normal/abnormal, first vs second survey",[[45,11],[47,9]],"0.805",stat="X2=0.06",ds='table 2, exact',notes=n2,q=q2,ql='methods|table footnote')
R("Chi-square test, DASS-21 anxiety normal/abnormal, first vs second survey",[[38,18],[43,13]],"0.398",stat="X2=0.7",ds='table 2, exact',notes=n2,q=q2,ql='methods|table footnote')
R("Chi-square test, DASS-21 stress normal/abnormal, first vs second survey",[[49,7],[47,9]],"0.787",stat="X2=0.07",ds='table 2, exact',notes=n2,q=q2,ql='methods|table footnote')
