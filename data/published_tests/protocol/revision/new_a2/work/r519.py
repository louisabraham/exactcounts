P=dict(status='counts',field='psychology / public health (tinea capitis irradiation)',ntc='~30',nwc='18',meth='monte_carlo',
 note='low (n=1345) vs high (n=1164) hair loss; chi-square with Monte Carlo significance; Tables 2-3 print X2 with asterisks only; data after multiple imputation (pooled), some % do not match n/group size; unemployment test (no counts) and ~12 GOF tests vs population rates (rates in Table S1, supplement) not recorded',
 q='To examine differences between women with high and low degrees of hair loss relative to other factors such as family status, unemployment, mental health conditions, and family and social problems, we performed chi-square tests for independence of measures with a Monte Carlo significance test followed by relative risk (RR) scores.',ql='methods')
R=[]
N=(1345,1164)
R.append(dict(test='Chi-square test for independence with Monte Carlo significance, married, low vs high hair loss (2x2)',counts=[[963,N[0]-963],[743,N[1]-743]],rstat='χ 2 (1) = 15.49',p='p < 0.001',
  ds='results text, derived: group n minus married',notes='rows: low (n=1345) / high (n=1164) hair loss; columns: married / not married; pooled multiple-imputation counts'))
rows=[('2','suicide attempts',16,11,'0.34',''),('2','depression',534,595,'34.48','***'),('2','emotional distress',702,787,'64.11','***'),('2','anxiety',474,412,'0.06',''),
('2','low self-esteem',633,776,'103.20','***'),('2','social anxiety',180,382,'135.59','***'),('2','suicidal ideation',59,73,'4.58','*'),('2','psychotherapy',296,257,'0.04',''),
('2','antidepressants/anti-anxiety drugs',379,251,'15.32','***'),
('3','marital problems',264,282,'9.23','*'),('3','intimate partner violence',264,282,'9.23','*'),('3','parent-child relationship difficulties',78,73,'0.29',''),
('3','child-to-parent violence',18,13,'0.26',''),('3','social abuse during childhood',366,423,'24.70','***'),('3','social abuse during adulthood',38,79,'22.58','***'),
('3','avoidance of social situations',248,373,'65.73','***')]
for tb,lab,a,b,x,st in rows:
    p,sig={'':('n.s. (no asterisk)','false'),'*':('<0.05 (*)',''),'***':('<0.005 (***)','')}[st]
    R.append(dict(test=f'Chi-square test for independence with Monte Carlo significance, {lab}, low vs high hair loss (2x2)',counts=[[a,N[0]-a],[b,N[1]-b]],rstat=f'X2={x}',p=p,sig=sig,
      ds=f'table {tb}, derived: group n minus yes',notes='rows: low (n=1345) / high (n=1164) hair loss; columns: yes / no; only asterisks (* p<0.05, *** p<0.005); pooled multiple-imputation counts',
      q=P['q']+'|* p < 0.05, *** p < 0.005.',ql='methods|table footnote'))
