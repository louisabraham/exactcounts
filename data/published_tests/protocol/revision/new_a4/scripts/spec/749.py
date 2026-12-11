P(749,'paediatrics (gut microbiome, VDAART cohort)','counts',18,18,'Table 1: 18 tests on counts across preeclampsia, sPTB and normal pregnancy groups (including 3 tests on missing data); test per row not stated')
q="We compared the study groups based on the exposure of interests (PE, sPTB and normal pregnancies) using Student’s t test and Chi-square or Fisher’s exact test, as appropriate.|Welch two-sample t-test; Pearson’s Chi-squared test; Fisher’s exact test."
ql='methods|table footnote'
nb="rows: yes / no; columns: preeclampsia (n=63), sPTB (n=36), normal pregnancy (n=572); no = n minus yes"
def B(t,y,nn,p,ds='table 1, derived (no = group n minus yes)',extra=''):
    R("Chi-square or Fisher exact test (not stated per row), "+t+", preeclampsia vs sPTB vs normal pregnancy (2x3)",[y,[a-b for a,b in zip(nn,y)]],p,method='unspecified',es='',ds=ds,notes=nb+extra,q=q,ql=ql,sw='R 4.1.1')
R("Chi-square or Fisher exact test (not stated per row), study site (Boston, San Diego, Seattle) by group (3x3)",[[11,17,35],[7,12,17],[167,188,217]],"0.06",fam='contingency_rxc',method='unspecified',es='',notes="rows: preeclampsia, sPTB, normal pregnancy; columns: Boston, San Diego, Seattle",q=q,ql=ql,sw='R 4.1.1')
R("Chi-square or Fisher exact test (not stated per row), child race (White, African American, other) by group (3x3)",[[17,38,7],[13,18,5],[194,270,103]],"0.31",fam='contingency_rxc',method='unspecified',es='',notes="rows: preeclampsia, sPTB, normal pregnancy; columns: White, African American, other (missing race excluded)",q=q,ql=ql,sw='R 4.1.1')
B("child race missing yes/no",[1,0,5],[63,36,572],"0.49")
B("infant antibiotic administered yes/no",[14,15,35],[63,36,569],"<0.001",extra="; normal pregnancy denominator 569 (3 missing; 35 = 6.2% of 569)")
B("infant antibiotic data missing yes/no",[0,0,3],[63,36,572],"0.77")
B("fetal sex male/female",[37,19,303],[63,36,572],"0.68")
R("Chi-square or Fisher exact test (not stated per row), treatment group 4400 IU / 400 IU vitamin D by group (2x3)",[[31,20,289],[32,16,283]],"0.82",method='unspecified',es='',notes="rows: 4400 IU / 400 IU; columns: preeclampsia, sPTB, normal pregnancy",q=q,ql=ql,sw='R 4.1.1')
B("delivery at 34-37 weeks yes/no",[11,24,7],[63,36,572],"<0.001")
B("delivery at <34 weeks yes/no",[6,12,1],[63,36,572],"<0.001")
B("C-section yes/no",[29,7,166],[63,36,572],"0.07")
B("breastfed yes/no",[23,18,311],[60,34,539],"0.02",extra="; denominators 60, 34, 539 (group n minus missing data 3, 2, 33; they fit the printed 38%, 53%, 58%)")
B("breastfeeding data missing yes/no",[3,2,33],[63,36,572],"0.95")
B("low birth weight <2500 g yes/no",[16,17,25],[63,36,572],"<0.001")
B("stool sample at months 3-6 yes/no",[26,15,224],[63,36,572],"0.91")
B("stool sample at year 1 yes/no",[43,26,367],[63,36,572],"0.52")
B("stool sample at year 3 yes/no",[48,33,424],[63,36,572],"0.06")
B("stool sample at year 4 yes/no",[32,17,264],[63,36,572],"0.78")
B("stool sample at year 5 yes/no",[14,8,129],[63,36,572],"0.99")
