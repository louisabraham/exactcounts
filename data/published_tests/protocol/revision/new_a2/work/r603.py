P=dict(status='counts',field='public health (sex workers, mental health)',ntc='17',nwc='17',sw='SAS software version 9.3',
 note='Table 1, mental health diagnosis yes (n=338) vs no (n=354); methods: Pearson chi-squared (Fisher for small cells); the Table 1 p equal the bivariate logistic p of Table 2 (chi-square and Wald p agree at the printed precision); place of service not recorded (one p per level vs reference, as odds ratios)',
 q='The differences in the characteristics between those who reported a mental health diagnosis and those who did not were assessed using the Mann-Whitney test for continuous variables and Pearson’s chi-squared test (or Fisher’s exact test for small cell counts) for categorical variables.',ql='methods')
R=[]
for lab,a,b,p in [('Indigenous ancestry',152,99,'<0.001'),('sexual/gender minority',128,49,'<0.001'),('injection drug use',173,104,'<0.001'),('non-injection drug use',288,192,'<0.001'),
 ('high school attainment or greater',155,206,'0.001'),('HIV positive',41,37,'0.485'),('STI positive',37,40,'0.883'),('injection use by partner',49,20,'<0.001'),('non-injection use by partner',143,99,'<0.001'),
 ('inconsistent condom use by clients',86,38,'<0.001'),('having sex while high',257,168,'<0.001'),('exchanging sex for drugs',130,78,'<0.001'),('physical/sexual violence by intimate partner',90,57,'0.001'),
 ('physical/sexual violence by clients',109,53,'<0.001'),('recent homelessness',128,85,'<0.001'),('childhood trauma',294,199,'<0.001'),('police harassment',159,118,'<0.001')]:
    R.append(dict(test=f"Pearson's chi-squared test (or Fisher for small cells), {lab}, mental health diagnosis yes vs no (2x2)",counts=[[a,338-a],[b,354-b]],p=p,ds='table 1, derived: n minus yes',notes='rows: MH diagnosis yes (n=338) / no (n=354); columns: yes / no'))
