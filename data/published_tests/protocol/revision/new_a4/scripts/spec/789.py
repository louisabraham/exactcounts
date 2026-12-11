P(789,'health services (telemedicine, clinician survey)','counts',24,24,'Table 1: 14 tests by department; Table 2: 10 tests by gender and by age group; test per row not stated (chi-square or Fisher); Table 3 has no p-values')
q="Chi-square tests, Fisher exact tests, and t tests assessed differences in outcomes among groups of interest."
nd="rows: Department of Medicine (n=135) / Department of Pediatrics (n=65)"
def T(t,a,b,p,n=nd,ds='table 1, exact'):
    R("Chi-square or Fisher exact test (not stated per row), "+t+(f" (2x{len(a)})" if len(a)>2 else ""),[a,b],p,method='unspecified',es='',ds=ds,notes=n,q=q,ql='methods')
T("clinician position (physician / advanced practice provider), medicine vs pediatrics",[100,35],[51,14],".77")
T("age group (6 classes), medicine vs pediatrics",[2,48,28,27,23,6],[0,17,18,16,11,2],".65")
T("gender (female, male, prefer not to say), medicine vs pediatrics",[85,47,3],[45,17,3],".49")
T("half-days per week of outpatient care (0-2, 3-4, 5-6, >=7), medicine vs pediatrics",[56,44,24,11],[16,22,15,11],".07")
T("share of telemedicine visits by video (0-24, 25-49, 50-74, >=75%), medicine vs pediatrics",[38,33,32,32],[26,9,10,20],".09")
T("half-days per week supervising trainees (0, 1-2, >=3), medicine vs pediatrics",[69,51,14],[34,19,12],".21")
for t,a,b,p in [("received a document on technical issues",83,47,".18"),("webinar on technical issues",47,17,".29"),("in-person training on technical issues",5,3,".72"),("received a document on communication strategies",35,24,".15"),("webinar on communication strategies",18,9,">.99"),("in-person training on communication strategies",1,2,".25"),("no video visit training",25,6,".14"),("other training",4,3,".68")]:
    T(t+" yes/no, medicine vs pediatrics",[a,135-a],[b,65-b],p,ds='table 1, derived (no = group n minus yes)')
ng="rows: female (n=130) / male (n=64)"; na="rows: younger than 50 (n=113) / older than 50 (n=85)"
for t,a,b,p,c,d,p2 in [("half-days per week of outpatient care (0-2, 3-4, 5-6, >=7)",[39,44,33,14],[30,21,5,8],".13",[41,38,24,10],[31,28,14,12],".35"),
  ("share of telemedicine visits by video (0-24, 25-49, 50-74, >=75%)",[47,30,28,25],[15,12,11,26],".02",[39,24,27,23],[25,17,14,29],".16"),
  ("half-days per week supervising trainees (0, 1-2, >=3)",[69,43,18],[29,27,8],".52",[63,35,15],[39,35,11],".45"),
  ("presence of burnout (yes / no)",[56,74],[22,42],".29",[55,58],[26,59],".01"),
  ("feeling overwhelmed after converting to video visits (more, similar, less)",[41,59,29],[12,28,24],".05",[31,59,23],[24,31,30],".02")]:
    T(t+", female vs male",a,b,p,n=ng,ds='table 2, exact')
    T(t+", younger vs older than 50 years",c,d,p2,n=na,ds='table 2, exact')
