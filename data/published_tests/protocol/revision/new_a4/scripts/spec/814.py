P(814,'oncology (oesophageal squamous cell carcinoma, lncRNA)','counts',7,7,'Table 1: 7 tests of clinicopathological parameters by NKILA expression (low n=69, high n=68); test per row not stated (Fisher or chi-square)')
q="Correlation between expression of NKILA and clinical pathological parameters was analyzed with Fisher’s exact test or chi-square test."
n="rows: low NKILA (n=69) / high NKILA (n=68)"
for t,a,b,p,x in [("age (<60, >=60)",[41,28],[33,35],"0.232",""),("gender (male, female)",[54,15],[53,15],"1.000",""),("alcohol (ever/current, never)",[43,26],[47,21],"0.473",""),("smoking (ever/current, never)",[28,41],[32,36],"0.493",""),
 ("tumor size (<5, >=5 cm)",[52,17],[62,6],"0.021",""),("differentiation (well/moderate, poor)",[52,17],[54,14],"0.684",""),("TNM stage (I-II, III)",[23,46],[45,46],"0.000","; high-expression row printed 45 (66.2) and 46 (33.8), which sum to 91, not 68 (33.8% of 68 is 23); copied as printed")]:
    R("Fisher exact or chi-square test (not stated per row), "+t+", low vs high NKILA expression",[a,b],p,method='unspecified',es='',notes=n+x,q=q,ql='methods')
