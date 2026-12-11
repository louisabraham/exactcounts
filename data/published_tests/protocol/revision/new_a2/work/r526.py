P=dict(status='counts',field='hepatology / intensive care',ntc='2',nwc='2',meth='exact',stat='prob',
 note='corticosteroids (n=82) vs no corticosteroids (n=58): sepsis and liver biopsy given as % only; counts rebuilt (unique integers); other comparisons are on measurements or regression',
 q='Continuous variables are described as median and interquartile range (IQR) or mean (± SD) and compared using Wilcoxon’s rank sum test; categorical variables are summarized as counts (percent) and compared using Fisher’s exact test.',ql='methods')
R=[dict(test='Fisher exact test, sepsis, corticosteroids vs no corticosteroids (2x2)',counts=[[40,42],[42,16]],p='0.006',ds='rebuilt from percentages (results text)',
  recon='49% of 82 = 40 (48.8%), 72% of 58 = 42 (72.4%); unique integers',notes='rows: corticosteroids (n=82) / none (n=58); columns: sepsis / no sepsis'),
 dict(test='Fisher exact test, liver biopsy done, corticosteroids vs no corticosteroids (2x2)',counts=[[56,26],[13,45]],p='< 0.001',ds='rebuilt from percentages (results text)',
  recon='68% of 82 = 56 (68.3%), 22% of 58 = 13 (22.4%); unique integers',notes='rows: corticosteroids (n=82) / none (n=58); columns: biopsy / no biopsy')]
