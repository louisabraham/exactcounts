q="Differences in baseline characteristics between early versus late initiators of IMV were analyzed with a t test or Mann–Whitney U test for continuous data and with a Chi-square or Fisher’s exact test for categorical data, as appropriate."
QUOTES={f"random_pmc-288-{i}":(q,"methods") for i in range(1,7)}
nt="paper: 'Chi-square or Fisher's exact test, as appropriate'; test per row not stated; large n, likely chi-square. Rows: early (n=1526) / late (n=353) IMV"
D=dict(method_reported="unspecified",exact_stat="",method_quote=q,method_quote_location="methods")
def yn(name,a,b,p):
    return dict(D,test_reported=f"chi-square or Fisher, {name} vs early/late IMV",counts=[[a,1526-a],[b,353-b]],reported_p=p,data_source="Table 1, derived (group size minus cases)",notes=nt)
def ml(name,c1,c2,p,cols,extra=""):
    return dict(D,test_reported=f"chi-square or Fisher, {name} vs early/late IMV",counts=[c1,c2],reported_p=p,data_source="Table 1, exact",notes=nt+f"; columns: {cols}"+extra)
NEW=[yn("congestive heart failure",132,49,"0.003"),yn("chronic lung disease",471,146,"<0.001"),yn("active malignancy",61,19,"0.25"),
 ml("days from symptom onset to ICU admission (<=3 / >3)",[346,1173],[95,256],"0.23","<=3 / >3","; rows sum to 1519 and 351 (missing values)"),
 ml("PaO2:FiO2 (>=300 / 200-299 / <200)",[165,318,735],[11,30,252],"<0.001",">=300 / 200-299 / <200","; only patients with PaO2 (1218 / 293)"),
 yn("shock",166,48,"0.15"),
 ml("renal SOFA score (0-4)",[1033,177,81,111,124],[236,28,12,31,46],"0.007","0 / 1 / 2 / 3 / 4"),
 ml("liver SOFA score (0 / 1 / 2-4)",[1386,105,35],[320,19,14],"0.13","0 / 1 / 2-4"),
 ml("coagulation SOFA score (0 / 1 / 2-4)",[1215,235,76],[298,44,11],"0.10","0 / 1 / 2-4"),
 ml("inflammation (inflamed / non-inflamed)",[251,873],[49,182],"0.71","inflamed / non-inflamed","; rows sum to 1124 and 231 (markers available)"),
 yn("corticosteroids",218,103,"<0.001"),yn("tocilizumab",241,88,"<0.001"),yn("prone positioning",609,166,"0.01"),yn("neuromuscular blockade",596,163,"0.01"),
 ml("number of ICU beds (<50 / 50-99 / >=100)",[537,426,563],[118,93,142],"0.51","<50 / 50-99 / >=100")]
UNCAP=(6,21,"Table 1: 15 more categorical comparisons")
