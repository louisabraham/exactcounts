P(768,'oncology (spinal bone tumours, SEER)','counts',15,15,'Table 1: 15 chi-square tests, test vs training set; the methods sentence names Pearson chi-square for treatment regimens, the only test named for categorical data')
q="Pearson’s chi-square analysis was used to evaluate different clinical characteristics between different treatment regimens."
n="rows: test set (n=342) / training set (n=795); columns: levels in printed order"
for t,a,b,p in [("age (<30, >=60, 30-59)",[80,125,137],[200,291,304],"0.783"),("sex (female, male)",[140,202],[343,452],"0.513"),("race (Black, other, White)",[21,34,287],[56,52,687],"0.135"),
 ("marital status (married, unmarried)",[167,175],[383,412],"0.846"),("year of diagnosis (2004-2009, 2010-2015)",[152,190],[339,456],"0.602"),("tumor size (<50, >129, 50-129 mm)",[80,71,191],[204,123,468],"0.096"),
 ("laterality (one site, paired site)",[335,7],[780,15],"0.818"),("grade (I, II, III, IV, unknown)",[43,57,46,48,148],[97,135,77,118,368],"0.446"),("radiation (no, yes)",[223,119],[508,287],"0.686"),
 ("chemotherapy (no/unknown, yes)",[242,100],[543,252],"0.442"),("surgery (no, yes)",[88,254],[224,571],"0.426"),("surgery with radiation (no, yes)",[274,68],[625,170],"0.633"),
 ("historic stage (localized, regional)",[136,206],[330,465],"0.599"),("histology (6 types)",[123,91,45,5,40,38],[271,229,111,10,105,69],"0.727")]:
    R("Pearson chi-square test, "+t+", test vs training set"+(f" (2x{len(a)})" if len(a)>2 else ""),[a,b],p,notes=n,q=q,ql='methods')
