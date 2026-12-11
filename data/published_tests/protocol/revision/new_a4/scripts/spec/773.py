P(773,'environmental health (drinking water, low-pressure events)','counts',94,92,'Table 3 (40 tests: 20 binary characteristics x LPE exposure and x disinfectant type; male and female rows are one test), Table 4 (22 tests), Table 5 (22 stratified tests); Table 2 (8 binary household tests, percentages only, not recorded); the two missed school/work p-values of Table 4 do not fit a chi-square on the n/N and look like Wilcoxon tests on days, not recorded; Table 5 p-values do not fit Pearson chi-square and look like p of the unadjusted RR models')
import json
q1="Survey responses were compared between LPE exposed and unexposed areas using a chi-square test for dichotomous variables and nonparametric Wilcoxon rank-sum tests for continuous variables.|From chi-square test or Wilcoxon rank-sum tests as appropriate."
q2="Survey responses were compared between LPE exposed and unexposed areas using a chi-square test for dichotomous variables and nonparametric Wilcoxon rank-sum tests for continuous variables.|From chi-square test or Wilcoxon rank-sum test as appropriate."
q5="In individual-level analysis, incidence of a health outcome was also calculated by age group in years (0–4, 5–17, 18–29, 30–49, and ≥50), sex (female or male), race/ethnicity [Hispanic, Black or African American, White, or Other (American Indian or Alaska Native, Asian, Native Hawaiian or other Pacific Islander)] and compared using a chi-square test.|From chi-square test or Wilcoxon rank-sum test as appropriate."
def clean(l): return l.rstrip('cdef').replace('personsc','persons').replace('illnessd','illness').replace('activitye','activity').replace('exposuref','exposure').replace('groupd','group')
for tab,lab,grp,a,b,p in json.load(open('/private/tmp/claude-502/-Users-louis-code-fast-multinomial/f33bcc18-8af3-41af-8611-853149f8a83b/scratchpad/a4/t773.json')):
    lab=clean(lab)
    if tab=='T3' and lab=='Female persons': continue
    if tab=='T4' and lab.startswith('Missed school'): continue
    t=[[a[0],a[1]-a[0]],[b[0],b[1]-b[0]]]
    if tab=='T3':
        if lab=='Male persons': lab='sex (male / female)'
        rows='LPE exposed / unexposed' if grp=='LPE' else 'chlorinated / chloraminated'
        R("Chi-square test, "+lab+", "+rows,t,p,ds='table 3, derived (no = N minus n)',notes="rows: "+rows+"; columns: yes, no (n/N printed); individuals",q=q1,ql='methods|table footnote')
    elif tab=='T4':
        R("Chi-square test, "+lab+" ("+grp+" block), LPE exposed vs unexposed",t,p,ds='table 4, derived (no = N minus n)',notes="rows: exposed / unexposed; columns: yes, no (n/N printed)",q=q2,ql='methods|table footnote')
    else:
        R("Chi-square test (footnote) or unadjusted RR model, "+grp+" yes/no, LPE exposed vs unexposed, stratum "+lab,t,p,method='unspecified',ds='table 5, derived (no = N minus n)',err='not_checkable',
          notes="rows: exposed / unexposed; columns: "+grp+" yes / no; the printed p does not fit a Pearson chi-square on these counts and looks like the p of the unadjusted risk ratio (log-binomial model clustered on utility and event) printed next to it",q=q5,ql='methods|table footnote')
