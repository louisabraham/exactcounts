P=dict(status='counts',field='hepatology / transplantation (UNOS registry)',ntc='~10',nwc='~10',sw='Stata version 18.0',
 note='Table 1 by ALF etiology (6 groups: 138, 325, 652, 117, 209, 1318); 6 binary recipient rows recorded; race not recorded (APAP column sums to 929 of 652, cells look misplaced); donor female not recorded (% fit other denominators); blood type and DM have no p (unknown column repeats Wilson values)',
 q='The Kruskal–Wallis test was used for continuous variables, and Pearson’s chi-squared test (χ 2 ) was used for categorical variables.',ql='table footnote')
N=[138,325,652,117,209,1318]
R=[]
for lab,y,p in [('female gender (recipient)',[51,244,512,98,124,901],'<0.001'),('college or university degree',[59,143,205,56,113,449],'<0.001'),('private insurance',[97,213,413,76,141,873],'0.641'),
 ('citizenship',[125,300,634,106,194,1242],'<0.001'),('ascites',[74,142,195,68,153,598],'<0.001'),('grade 3/4 hepatic encephalopathy',[81,167,451,62,48,798],'<0.001')]:
    R.append(dict(test=f"Pearson's chi-squared test, {lab} by ALF etiology (viral, DILI, APAP, AIH, Wilson, unknown) (2x6)",counts=yn(y,N),p=p,ds='table 1, derived: n minus yes',notes='rows: yes / no; columns: viral, DILI, APAP, AIH, Wilson disease, unknown'))
