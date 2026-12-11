Q="for binary or categorical variables, Chi‐square with the Fisher’s exact test was used."
QUOTES={f"random_pmc-395-{j}":(Q,"methods") for j in range(1,7)}
def r(v,c,p,ds,rn="",note="",pre="chi-square with Fisher exact (not stated per row), "):
    return dict(test_family="contingency_2xk",test_reported=pre+v,method_reported="unspecified",counts=c,reported_p=p,data_source=ds,reconstruction_note=rn,notes=note,method_quote=Q,method_quote_location="methods")
G2="pwMS with no or mild COVID-19 (n = 1887) vs moderate COVID-19 (n = 8), "
NEW=[r("rituximab-treated MS vs non-MS KPSC members, max COVID-19 severity death yes/no, COVID-19 population",[[0,24],[922,64598]],"1.0","table 1, derived: other = group n minus count","other = group n (24, 65,520) minus deaths","rows: RTX-MS, non-MS; columns: death, other"),
 r(G2+"sex female/male",[[1359,528],[5,3]],"0.5497","table 2, derived: other = group n minus count","male = group n (1887, 8) minus females","rows: no/mild, moderate; columns: female, male"),
 r(G2+"race/ethnicity white/black/Hispanic/other",[[864,293,593,137],[3,0,5,0]],"0.357","table 2, exact",note="rows: no/mild, moderate; columns: White, Black, Hispanic, Other"),
 r(G2+"MS-related disability walker-dependent / wheelchair-dependent or worse / less disabled",[[178,161,1386],[0,1,7]],"0.6481","table 2, derived: third level = denominator minus the two printed levels","disability available for 1725 pwMS (footnote 2); no/mild third level = 1725 - 178 - 161 = 1386 (178/1725 = 10.3% as printed); moderate third level = 8 - 0 - 1 = 7 (all 8 assumed available)","rows: no/mild, moderate; columns: EDSS 6.5, EDSS >= 7.0, less (not printed)"),
 r(G2+"dose at last infusion >=1000 mg / <1000 mg",[[297,1590],[4,4]],"0.0082","table 2, exact",note="rows: no/mild, moderate; columns: >=1000 mg, <1000 mg"),
 r(G2+"cumulative dose (5 classes)",[[120,441,354,542,430],[2,2,1,2,1]],"0.2994","table 2, exact",note="rows: no/mild, moderate; columns: >8000, >3000-8000, >2000-3000, >1000-2000, <=1000 mg"),
]
