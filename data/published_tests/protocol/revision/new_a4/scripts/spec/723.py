P(723,'medicine (pulmonology, interstitial lung disease)','counts',8,8,'Table 1 UIP vs non-UIP: 8 tests on counts; percentages use 53 / 86 as denominators, but the category counts sum to the group sizes 56 / 83')
q="Categorical variables were analysed using the Chi-squared test or Fisher test."
n="rows: UIP (n=56) / non-UIP (n=83); the printed percentages fit denominators 53 and 86, but the FVC and aetiology counts sum to 56 and 83 (group sizes of the header); no = group n minus yes"
for t,c,p in [("female/male",[[31,25],[66,17]],"0.004"),("smokers yes/no",[[21,35],[7,76]],"0.000"),
  ("aetiology CTD-ILD yes/no",[[24,32],[40,43]],"0.604"),("aetiology IPF yes/no",[[24,32],[0,83]],"0.000"),
  ("aetiology sarcoidosis yes/no",[[0,56],[15,68]],"0.000"),("aetiology HP yes/no",[[3,53],[7,76]],"0.740"),("aetiology others yes/no",[[5,51],[21,62]],"0.016")]:
    R("Chi-squared test or Fisher test (not stated per row), "+t+", UIP vs non-UIP",c,p,method='unspecified',es='',ds='table 1, derived (no = group n minus yes)',notes=n,q=q,ql='methods')
    if t.startswith('smokers'):
        R("Chi-squared test or Fisher test (not stated per row), FVC % predicted (>=70, 50-69, <50), UIP vs non-UIP (2x3)",[[32,20,4],[45,28,10]],"0.641",method='unspecified',es='',ds='table 1, exact',notes="rows: UIP / non-UIP; columns: >=70%, 50-69%, <50%",q=q,ql='methods')
