P=dict(status='counts',field='obstetrics / nutrition (RCT)',ntc='3',nwc='3',sw='GraphPad Prism 8.4.3',
 note='Table 2, HN001 (n=172) vs placebo (n=176); test per row not stated, chi-square is the only categorical test in methods',
 q='Significant differences between groups were evaluated using unpaired student’s t-tests, the Mann–Whitney U test or the Chi-square test.',ql='methods')
R=[]
for lab,a,b,p in [('obesity',32,39,'0.412'),('diagnosed GDM (IADPSG)',13,25,'0.047'),('diagnosed GDM (NZ definition)',3,10,'0.053')]:
    R.append(dict(test=f'Chi-square test, {lab}, HN001 vs placebo (2x2)',counts=[[a,172-a],[b,176-b]],p=p,ds='table 2, derived: n minus yes',notes='rows: HN001 (n=172) / placebo (n=176); columns: yes / no'))
