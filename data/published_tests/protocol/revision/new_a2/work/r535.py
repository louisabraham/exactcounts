P=dict(status='counts',field='forensic psychiatry',ntc='~39',nwc='19',meth='exact',stat='prob',sw='SPSS 16.0',
 note='Table 1 filicide (N=20) vs comparison (N=20), Fisher two-tailed; three rows have a denominator of 19 (from %); Table 2 PCL-R items: chi-square df=2 on 3 score levels, only % of 2 merged levels printed, not recorded',
 q="Chi-square analysis and Fisher's Exact Test were used to compare differences in frequencies between the groups.|* Fisher's Exact test, two- tailed, ns = not significant",ql='methods|table footnote')
R=[]
rows=[('stabbing',4,20,16,20,'0.000'),('intoxicated with alcohol',8,20,16,20,'0.017'),('attempted suicide immediately after',10,20,0,20,'0.000'),('motive quarrel',2,20,10,20,'0.014'),
('previous offending',4,20,13,20,'0.010'),('violent offending',3,20,9,19,'0.041'),('property offending',4,20,12,20,'0.022'),('previous psychiatric hospitalization',6,20,13,20,'0.056'),
('previous documented suicidal behavior',8,20,9,20,'ns'),('employed at the time of offence',10,19,3,20,'0.019'),('biological parent of any child',19,20,12,20,'0.020'),
('personality disorder',11,20,15,20,'ns'),('borderline personality',2,20,4,20,'ns'),('antisocial personality',1,20,7,20,'0.044'),('alcohol abuse/dependence',4,19,14,20,'0.004'),
('personality disorder and alcohol a/d',2,20,12,20,'0.002'),('full criminal responsibility',5,20,14,20,'0.010'),('diminished criminal responsibility',10,20,4,20,'0.096'),('no criminal responsibility',5,20,2,20,'ns')]
for lab,a,na,b,nb,p in rows:
    d=dict(test=f"Fisher's exact test, two-tailed, {lab}, filicide vs comparison (2x2)",counts=[[a,na-a],[b,nb-b]],p=p,ds='table 1, derived: n minus yes',notes='rows: filicide / comparison; columns: yes / no')
    if p=='ns': d['sig']='false'
    if na==19 or nb==19: d['ds']='table 1, derived: denominator 19 from the printed %'; d['notes']+='; printed % fits a denominator of 19 (one missing), not 20'
    R.append(d)
