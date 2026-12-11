P=dict(status='counts',field='oncology genomics (renal cell carcinoma)',ntc='27',nwc='27',meth='exact',stat='prob',sw='R version 3.3.2',
 note='Table 2: mutation frequency, primary vs metastasis, cohort 1 (349 vs 229) and cohort 2 (177 vs 80), raw Fisher p recorded (q-values also printed); cohort 1 VHL counts (261 + 170) exceed the all-samples 386; Table 3 (9 tests) not recorded: gene labels look shifted by one row and the % fit n = 96, not the printed n = 87',
 q='Differences in alterations were analysed using Fisher’s exact test, and corrected using Benjamini–Hochberg procedure.|P-values are calculated using fisher exact test and corrected using Benjamini-Hochberg.',ql='methods|table footnote')
R=[]
for coh,n1,n2,rows in [('cohort 1',349,229,[('VHL',261,170,'0.92'),('PBRM1',136,106,'0.09'),('SETD2',88,57,'1'),('BAP1',50,30,'0.71'),('KDM5C',40,35,'0.21'),('PTEN',44,35,'0.39'),('TP53',31,34,'0.03'),('TSC1',23,16,'0.87'),('TET2',18,11,'1')]),
 ('cohort 2',177,80,[('VHL',125,62,'0.23'),('PBRM1',50,26,'0.56'),('SETD2',54,25,'1'),('BAP1',24,11,'1'),('KDM5C',9,10,'0.15'),('PTEN',12,8,'0.18'),('TP53',23,13,'0.56'),('TSC1',9,8,'0.18'),('TET2',10,10,'0.08')])]:
    for g,a,b,p in rows:
        R.append(dict(test=f'Fisher exact test, {g} mutation, primary tumours vs metastases, {coh} (2x2)',counts=[[a,n1-a],[b,n2-b]],p=p,ds='table 2, derived: N minus mutated',
          notes=f'rows: primary (N={n1}) / metastases (N={n2}); columns: mutated / not; unadjusted p (BH q-value also printed)'))
