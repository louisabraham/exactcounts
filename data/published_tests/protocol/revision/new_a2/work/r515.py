P=dict(status='counts',field='cardiology (cohort)',ntc='19',nwc='19',note='Table 1, PROMISE vs PCI-2013 cohort; chi-square named in methods',sw='R 4.2.0',
 q='Categorical variables were expressed as numbers (percentages) and compared using χ2 test.',ql='methods')
R=[]
N=(5339,5701)
b=[('age >=65',1795,1512,'<0.001'),('female',1274,1243,'0.010'),('body mass index >=28',1148,1202,'0.592'),
('diabetes',2627,2320,'<0.001'),('hypertension',4798,4685,'<0.001'),('dyslipidemia',4983,4759,'<0.001'),('peripheral artery disease',285,161,'<0.001'),
('chronic kidney disease',122,29,'<0.001'),('prior myocardial infarction',981,1196,'<0.001'),('prior stroke',757,559,'<0.001'),('prior PCI',1399,1454,'0.402'),
('prior CABG',112,232,'<0.001'),('LDL-c <=1.8',1560,1455,'<0.001'),('LVEF <40%',73,51,'0.019'),('LM/TVD',2330,208,'<0.001'),('unsuccessful PCI',161,113,'<0.001')]
for lab,a,c,p in b[:3]:
    R.append(dict(test=f'χ2 test, {lab}, PROMISE vs PCI-2013 (2x2)',counts=[[a,N[0]-a],[c,N[1]-c]],p=p,ds='table 1, derived: n minus yes',notes='rows: PROMISE (n=5339) / PCI-2013 (n=5701); columns: yes / no'))
R.append(dict(test='χ2 test, smoking history (current, former, non-smoker), PROMISE vs PCI-2013 (2x3)',counts=[[1110,1906,2323],[3166,70,2465]],p='<0.001',ds='table 1, exact',notes='rows: PROMISE / PCI-2013; columns: current, former, non-smoker'))
R.append(dict(test='χ2 test, type of CAD (ACS, CCS), PROMISE vs PCI-2013 (2x2)',counts=[[1739,3600],[3085,2616]],p='<0.001',ds='table 1, exact',notes='rows: PROMISE / PCI-2013; columns: ACS / CCS'))
for lab,a,c,p in b[3:15]:
    R.append(dict(test=f'χ2 test, {lab}, PROMISE vs PCI-2013 (2x2)',counts=[[a,N[0]-a],[c,N[1]-c]],p=p,ds='table 1, derived: n minus yes',notes='rows: PROMISE (n=5339) / PCI-2013 (n=5701); columns: yes / no'))
R.append(dict(test='χ2 test, SYNTAX score (<=22, 23-32, >=33), PROMISE vs PCI-2013 (2x3)',counts=[[4637,575,125],[5140,469,92]],p='<0.001',ds='table 1, exact',notes='rows: PROMISE / PCI-2013; columns: <=22, 23-32, >=33'))
for lab,a,c,p in b[15:]:
    R.append(dict(test=f'χ2 test, {lab}, PROMISE vs PCI-2013 (2x2)',counts=[[a,N[0]-a],[c,N[1]-c]],p=p,ds='table 1, derived: n minus yes',notes='rows: PROMISE (n=5339) / PCI-2013 (n=5701); columns: yes / no'))
