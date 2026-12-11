P(780,'pulmonology (bronchiectasis registry)','counts',20,20,'Table 1: 20 comparisons of categorical variables, ACT users vs non-users; the test for categorical variables is not named (methods name only the Mann-Whitney U test for two-group comparisons)')
q="Comparisons between two groups used the Mann–Whitney U test."
n="rows: regular airway clearance management (n=8739) / no regular airway clearance management (n=7984); test for categorical variables not named"
A,B=8739,7984
def bin_(t,a,b,p):
    R("Test not named (only Mann-Whitney named for two-group comparisons), "+t+" yes/no, ACT users vs non-users",[[a,A-a],[b,B-b]],p,method='unspecified',es='',ds='table 1, derived (no = group n minus yes)',notes=n,q=q,ql='methods')
bin_("female",5513,4669,"<0.0001")
R("Test not named (only Mann-Whitney named for two-group comparisons), smoking status (never, ex, current), ACT users vs non-users (2x3)",[[4952,3454,333],[4001,3237,746]],"<0.0001",method='unspecified',es='',notes=n+"; p printed on the current smoker row",q=q,ql='methods')
for t,a,b,p in [("cardiovascular disorders",2711,2752,"<0.0001"),("stroke",315,273,"0.52"),("diabetes",845,863,"0.015"),("liver disease",46,49,"0.45"),("chronic renal failure",341,317,"0.82"),("COPD",2072,2201,"<0.0001"),("asthma",3002,2207,"<0.0001"),("osteoporosis",1263,947,"<0.0001"),("depression",1298,1066,"0.0054"),("solid tumour",950,893,"0.52")]:
    bin_(t,a,b,p)
R("Test not named (only Mann-Whitney named for two-group comparisons), aetiology (9 categories), ACT users vs non-users (2x9)",[[3416,1862,573,592,302,364,285,250,1095],[3009,1728,776,546,523,330,179,202,691]],"<0.0001",method='unspecified',es='',notes=n+"; columns: idiopathic, post-infective, COPD, asthma, tuberculosis, immunodeficiency, ABPA, rheumatoid arthritis, other; p printed on the 'other' row",q=q,ql='methods')
bin_("does not produce daily sputum",1767,2985,"<0.0001")
R("Test not named (only Mann-Whitney named for two-group comparisons), mMRC score (0-4 and missing), ACT users vs non-users (2x6)",[[2165,2940,1923,1125,507,79],[2214,2531,1659,1043,383,154]],"<0.0001",method='unspecified',es='',notes=n+"; columns: mMRC 0, 1, 2, 3, 4, missing; p printed on the missing row; ordinal, can also be a Mann-Whitney test",q=q,ql='methods')
for t,a,b,p in [("long-term macrolide treatment",1878,975,"<0.0001"),("other long-term oral antibiotics",496,298,"<0.0001"),("inhaled/nebulised antibiotics",958,343,"<0.0001"),("inhaled corticosteroids",4927,3660,"<0.0001")]:
    bin_(t,a,b,p)
R("Test not named (only Mann-Whitney named for two-group comparisons), region (UK, Western/Northern, Southern, Central/Eastern Europe), ACT users vs non-users (2x4)",[[4807,1830,1752,350],[3356,1374,2543,711]],"<0.0001",method='unspecified',es='',notes=n,q=q,ql='methods')
