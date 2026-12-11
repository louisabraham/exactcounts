P=dict(status='counts',field='paediatrics / epidemiology',ntc='12',nwc='12',note='Table 2, weight categories by maternal depression group (chronic, episodic, not depressed); chi-square named in methods; t-test/ANOVA rows not counted',
 sw='Stata 11.0',q="Chi-squared tests of association, analysis of variance (ANOVA) and Student's t-tests were applied to evaluate the relationships between exposure to prenatal and/or postnatal depression and weight/length percentiles, risk for underweight and risk for overweight and obesity.",ql='methods')
R=[]
data=[('overweight (>=85th percentile weight for length) at birth',[1,4,8],[21,42,121],'0.74'),
('overweight at 6 months',[4,9,34],[21,41,116],'0.47'),
('overweight at 12 months',[2,9,37],[20,38,114],'0.096'),
('overweight at 2 years',[5,16,50],[20,40,115],'0.30'),
('obese (>=95th percentile weight for length) at birth',[0,3,1],[21,42,121],'0.04'),
('obese at 6 months',[1,4,15],[21,41,116],'0.52'),
('obese at 12 months',[0,4,18],[20,38,115],'0.14'),
('obese at 2 years',[3,9,24],[20,40,115],'0.79'),
('underweight (<5th percentile weight for age) at birth',[1,4,5],[21,42,126],'0.38'),
('underweight at 6 months',[2,0,1],[21,41,117],'0.01'),
('underweight at 12 months',[4,2,4],[20,40,120],'0.01'),
('underweight at 2 years',[1,1,2],[20,40,118],'0.65')]
for lab,y,n,p in data:
    R.append(dict(test=f'Chi-squared test of association, {lab} by maternal depression group (chronic, episodic, not depressed) (2x3)',counts=yn(y,n),p=p,
      ds='table 2, derived: N/Total minus n',notes='rows: yes / no; columns: chronic, episodic, not depressed; test per row not stated in the table, chi-square from methods'))
