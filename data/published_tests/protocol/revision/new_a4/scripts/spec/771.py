P(771,'neurology (parkinsonism imaging)','counts',19,19,'Table 1 (3 tests, 3 groups) and Tables 2-3 (16 tests of positive test results, PD vs MSA or PSP, all and early cases)')
q="To compare the categorical variables among groups, the chi-square test was applied."
R("Chi-square test, sex (M/F) by group PD, MSA, PSP (2x3)",[[29,9,4],[41,7,6]],"0.252",notes="rows: male / female; columns: PD (n=70), MSA (n=16), PSP (n=10)",q=q,ql='methods')
R("Chi-square test, Hoehn and Yahr stage (1-5) by group PD, MSA, PSP (3x5)",[[5,30,27,4,4],[1,3,8,2,2],[0,1,5,2,2]],"0.010",fam='contingency_rxc',notes="rows: PD, MSA, PSP; columns: stage 1 to 5 (ordinal, tested by chi-square per methods)",q=q,ql='methods')
R("Chi-square test, de novo yes/no by group PD, MSA, PSP (2x3)",[[29,12,4],[41,4,6]],"0.007",ds='table 1, derived (no = group n minus yes)',notes="rows: de novo yes / no; columns: PD (n=70), MSA (n=16), PSP (n=10)",q=q,ql='methods')
tests=[('table 2','PD (n=70) vs MSA (n=16)',70,16,[('M/P ratio <0.28 positive',61,7,'<0.001'),('cardiac MIBG <2.0 positive',47,0,'<0.001'),('both tests positive',42,0,'<0.001'),('at least one test positive',67,7,'<0.001')]),
 ('table 2','PD (n=70) vs PSP (n=10)',70,10,[('M/P ratio >0.21 positive',55,3,'0.001'),('cardiac MIBG <2.0 positive',47,1,'0.001'),('both tests positive',33,1,'0.026'),('at least one test positive',70,3,'<0.001')]),
 ('table 3','early PD (n=46) vs early MSA (n=11)',46,11,[('M/P ratio <0.28 positive',41,4,'<0.001'),('MIBG <2.0 positive',31,0,'<0.001'),('both tests positive',28,0,'<0.001'),('at least one test positive',44,4,'<0.001')]),
 ('table 3','early PD (n=46) vs early PSP (n=6)',46,6,[('M/P ratio >0.21 positive',35,1,'0.003'),('MIBG <2.0 positive',31,0,'0.002'),('both tests positive',20,0,'0.040'),('at least one test positive',46,1,'<0.001')])]
for tab,cmp,n1,n2,items in tests:
    for t,a,b,p in items:
        R("Chi-square test (methods), "+t+", "+cmp,[[a,n1-a],[b,n2-b]],p,ds=tab+', derived (negative = group n minus positive)',notes="rows: "+cmp.replace(' vs ',' / ')+"; columns: positive, negative",q=q,ql='methods')
