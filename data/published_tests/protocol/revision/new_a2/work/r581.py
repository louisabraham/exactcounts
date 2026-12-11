P=dict(status='counts',field='oncology / nutritional epidemiology',ntc='8',nwc='8',
 note='Table 1 by tertile of NRF9.3 score (234, 234, 235); chi-square per footnote; p printed as <0.05 for 3 rows',
 q='* p values were determined using a Chi-square test for categorical variables, and one-way ANOVA or Kruskal–Wallis for continuous variables.',ql='table footnote')
N=[234,234,235]
R=[dict(test='Chi-square test, deaths by tertile of NRF9.3 score (2x3)',counts=yn([56,31,43],N),p='<0.05',ds='table 1, derived: patients minus deaths',notes='rows: died / alive; columns: T1, T2, T3')]
for lab,y,p in [('ever cigarette smoking',[26,16,26],'0.20'),('ever alcohol drinking',[56,50,43],'0.33'),('ever dietary change',[50,57,61],'0.49'),('ever menopause',[163,160,185],'<0.05')]:
    R.append(dict(test=f'Chi-square test, {lab} by tertile of NRF9.3 score (2x3)',counts=yn(y,N),p=p,ds='table 1, derived: n minus yes',notes='rows: yes / no; columns: T1, T2, T3'))
R.append(dict(test='Chi-square test, parity (<=1, >=2) by tertile of NRF9.3 score (2x3)',counts=[[184,152,169],[50,82,66]],p='<0.05',ds='table 1, exact',notes='rows: parity <=1 / >=2; columns: T1, T2, T3'))
R.append(dict(fam='contingency_rxc',test='Chi-square test, educational level (3 levels) by tertile of NRF9.3 score (3x3)',counts=[[121,53,60],[117,56,61],[137,38,60]],p='0.22',ds='table 1, exact',notes='rows: T1, T2, T3; columns: junior secondary or below, senior high/technical, college or above'))
R.append(dict(fam='contingency_rxc',test='Chi-square test, income per month (3 levels) by tertile of NRF9.3 score (3x3)',counts=[[147,63,24],[131,67,36],[143,64,28]],p='0.46',ds='table 1, exact',notes='rows: T1, T2, T3; columns: <5000, 5000-10,000, >=10,000 yuan'))
