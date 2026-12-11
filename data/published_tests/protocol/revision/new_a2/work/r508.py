P=dict(status='counts',field='interventional cardiology / angiology',ntc='14',nwc='14',sw='SPSS 20',
 note='tables are images (read from src/img/508_*); first 10 vs following 11 patients; Fisher for 2x2 tables, chi-square for larger tables (methods); smoking following-cases column sums to 10 (never printed 8 (81.8%)); arterial access recorded as right femoral vs other',
 q='Statistical testing was performed with the Mann-Whitney U test for continuous variables, with the Fisher exact test for categorical variables when organized in two by two tables and chi-squared test when organized in larger tables.',ql='methods')
R=[]
def f(lab,a,b,p,tb):
    R.append(dict(meth='exact',stat='prob',test=f'Fisher exact test, {lab}, first 10 vs following 11 cases (2x2)',counts=[[a,10-a],[b,11-b]],p=p,ds=f'table {tb} (image), derived: n minus yes',notes='rows: first cases (N=10) / following cases (N=11); columns: yes / no; values read from the table image'))
def c(lab,lv,a,b,p,tb):
    R.append(dict(meth='asymptotic',stat='chisq',test=f'chi-squared test, {lab} ({", ".join(lv)}), first 10 vs following 11 cases (2x{len(lv)})',counts=[a,b],p=p,ds=f'table {tb} (image), exact',notes='rows: first / following cases; columns: '+', '.join(lv)+'; values read from the table image'))
f('female gender',3,6,'0.387',1); f('hypertension',7,11,'0.090',1); f('dyslipidemia',3,3,'1.0',1)
c('smoking status',['never','former','current'],[8,1,1],[8,2,0],'0.510',1)
f('diabetes mellitus',4,5,'1.0',1); f('prior PTA',2,2,'1.0',1); f('left ventricular ejection fraction < 50%',3,1,'0.221',1); f('glomerular filtration rate < 60 mL/min',3,2,'0.635',1)
c('Fontaine class',['2A','2B','4','NA'],[1,6,1,2],[1,1,1,8],'0.155',1)
c('procedure',['angiography only','PTA','RSD'],[3,4,3],[0,4,7],'0.102',1)
f('right femoral arterial access',6,10,'0.149',2); f('no injection of ICM',2,10,'0.002',2); f('use of unidirectional valve',8,11,'0.214',2); f('use of Swan-Ganz catheter',5,1,'0.063',2)
R[8]['notes']+='; Fontaine class 3 (0/0) dropped'
