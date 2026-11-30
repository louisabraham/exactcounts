Q='Statistical data on the prevalence, odds ratio, 95% confidence interval, chi-squared, and p-value of 675 4G/4G (PAI-1) genotype carriage in EPL1 and EPL2 groups versus healthy pregnant and non-pregnant controls (NPC + PC).|CHI Squared'
STATUS='counts'
ROWS=[
 dict(test_reported='Chi-squared test, 675 4G/4G (PAI-1) carriage (carrier / non-carrier), EPL2 vs healthy controls NPC + PC1 (2x2)',
      method='asymptotic', quote=Q, quote_loc='table header|table header',
      counts=[[7,5],[5,21]], p='0.010469', stat='6.5533', src='rebuilt from % of table 5 (58.3% of 12, 19.2% of 26; unique)',
      recon='EPL2 n = 12 and EPL1 n = 11 (Table 3), controls NPC + PC1 = 18 + 8 = 26 (Table 1); carriers = % x n, unique integer; non-carriers = n minus carriers',
      notes='rows: EPL2 (n=12) / NPC + PC1 controls (n=26); columns: 4G/4G carrier / not carrier; group sizes of the genotyped women are not stated, assumed equal to the group n; printed OR 6.44 and X2 6.5533 do not fit these counts (OR 5.88, X2 5.81); 2 tests on counts, both recorded'),
 dict(test_reported='Chi-squared test, 675 4G/4G (PAI-1) carriage (carrier / non-carrier), EPL1 vs healthy controls NPC + PC1 (2x2)',
      method='asymptotic', quote=Q, quote_loc='table header|table header',
      counts=[[3,8],[5,21]], p='0.9810', stat='0.056', src='rebuilt from % of table 5 (27.2% of 11, 19.2% of 26; unique)',
      recon='EPL1 n = 11 (Table 3), controls 26 (Table 1); 27.2% printed for 3/11 = 27.27%; non-carriers = n minus carriers',
      notes='rows: EPL1 (n=11) / NPC + PC1 controls (n=26); columns: 4G/4G carrier / not carrier; printed X2 0.056 and p 0.9810 do not agree with each other (X2 0.056 gives p 0.81) and do not fit these counts (X2 0.29, p 0.59); printed OR 1.0222 (counts give 1.58)'),
]
