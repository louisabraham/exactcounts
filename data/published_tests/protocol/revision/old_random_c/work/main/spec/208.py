q="To compare between groups, Wilcoxon signed-rank tests, and chi-squared tests were used. | cChi-Squared Test."
QUOTES={f"random_pmc-208-{i}":(q,"methods|table footnote") for i in range(1,7)}
D=dict(method_reported="asymptotic",exact_stat="chisq",method_quote=q,method_quote_location="methods|table footnote")
def sex(a,na,b,nb,p,an,g1,g2):
    return dict(D,test_reported=f"chi-squared test, sex (female/male), {g1} (n={na}) vs {g2} (n={nb}), analysis {an}",counts=[[a,b],[na-a,nb-b]],reported_p=p,data_source="table 2, derived (second row = group n minus count)",notes=f"rows: female / male; columns: {g1} / {g2}")
def cog(c,p,an,g1,g2):
    return dict(D,test_reported=f"chi-squared test, cognitive diagnosis (CN/MCI), {g1} vs {g2}, analysis {an}",counts=c,reported_p=p,data_source="table 2, exact",notes=f"rows: CN / MCI; columns: {g1} / {g2}")
def race(a,na,b,nb,p,an,g1,g2):
    return dict(D,test_reported=f"chi-squared test, race white vs non-white, {g1} vs {g2}, analysis {an}",counts=[[a,b],[na-a,nb-b]],reported_p=p,data_source="table 2, derived (second row = group n minus count)",notes=f"rows: white / non-white; columns: {g1} / {g2}; test may use all race categories (footnote lists them), only white printed")
NEW=[sex(307,707,478,860,"<0.001",3,"MBI present","MBI absent"),
     cog([[233,564],[474,296]],"<0.001",3,"MBI present","MBI absent"),
     race(581,707,679,860,"0.008",3,"MBI present","MBI absent"),
     sex(871,1902,6120,10019,"<0.001",4,"MBI present","MBI absent"),
     cog([[783,7845],[1119,2174]],"<0.001",4,"MBI present","MBI absent"),
     race(1590,1902,7679,10019,"<0.001",4,"MBI present","MBI absent")]
UNCAP=(6,12,"Table 2, analyses 3 and 4: sex, cognitive diagnosis, race")
NOTE="Analysis 3, race: 581/707 vs 679/860 gives p near 0.11 as a 2 x 2 table, printed 0.008. The test likely uses all race categories (not printed). Recorded as a 2 x 2 table with a note, as the old rows."
