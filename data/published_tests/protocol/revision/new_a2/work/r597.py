P=dict(status='counts',field='nephrology / infectious diseases (MERS)',ntc='11',nwc='11',sw='SPSS version 19.0',
 note='Table 2, AKI (n=8) vs no AKI (n=22); chi-square named for categorical variables; several p (male 1.0) look like Fisher values; "ACR or PCR >= 100" no-AKI printed 9 (70.9), 9/22 = 40.9%',
 q='We used the Student t -test and the Wilcoxon signed-rank test to determine means and SDs for continuous variables, and the chi-square test for categorical variables.',ql='methods')
R=[]
for lab,a,b,p in [('male',5,12,'1.0'),('diabetes',2,2,'0.28'),('hypertension',4,4,'0.10'),('CKD',2,1,'0.17'),('any morbidity',5,5,'0.06'),('anti-viral treatment',4,10,'1.0'),
 ('ACR or PCR >= 100 mg/g Cr',6,9,'0.22'),('ACR >= 100 mg/g Cr',6,5,'0.028'),('ACR >= 300 mg/g Cr',6,5,'0.028'),('PCR >= 100 mg/g Cr',5,8,'0.24'),('PCR >= 300 mg/g Cr',5,6,'0.10')]:
    R.append(dict(test=f'chi-square test, {lab}, AKI vs no AKI (2x2)',counts=[[a,8-a],[b,22-b]],p=p,ds='table 2, derived: n minus yes',notes='rows: AKI (n=8) / no AKI (n=22); columns: yes / no'))
