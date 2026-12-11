M="The SPSS13.0 program was used for calculation of interrelationships between the analyzed p-ERK1/2 or PI3-K and histological or clinical factors by χ2 independence test."
F="Fisher's exact probability test was also used for analyzing statistical association between the two independent sample groups."
QUOTES={}
for j,(mk,st,cmp) in enumerate([("pERK","10.04","surrounding tissues"),("PI3-K","21.77","surrounding tissues"),("pERK","7.78","adenoma polyps"),("PI3-K","5.06","adenoma polyps"),("pERK","23.35","chronic cholecystitis"),("PI3-K","19.67","chronic cholecystitis")],1):
    pass
R="Overall, the frequency of samples positive for p-ERK1/2 and PI3-K in gallbladder adenocarcinomas was significantly higher than that in surrounding tissues (χ2pERK = 10.04, P < 0.01; χ2PI3-K = 21.77, P < 0.01), in adenoma polyps (χ2pERK = 7.78, P < 0.01; χ2PI3-K = 5.06, P < 0.01), and in chronic cholecystitis (χ2pERK = 23.35, P < 0.01; χ2PI3-K = 19.67, P < 0.01)."
SEG={"surrounding tissues":"significantly higher than that in surrounding tissues (χ2pERK = 10.04, P < 0.01; χ2PI3-K = 21.77, P < 0.01)","adenoma polyps":"in adenoma polyps (χ2pERK = 7.78, P < 0.01; χ2PI3-K = 5.06, P < 0.01)","chronic cholecystitis":"and in chronic cholecystitis (χ2pERK = 23.35, P < 0.01; χ2PI3-K = 19.67, P < 0.01)."}
for j,k in zip(range(1,7),["surrounding tissues"]*2+["adenoma polyps"]*2+["chronic cholecystitis"]*2):
    QUOTES[f"random_pmc-378-{j}"]=(M+" | Overall, the frequency of samples positive for p-ERK1/2 and PI3-K in gallbladder adenocarcinomas was ... "+SEG[k],"methods|results text")
def r(v,c,p,tab,ds=None,rn="",note="",st="",meth="asymptotic",q=M,l="methods",tr=None):
    d=dict(test_family="contingency_2xk",test_reported=tr or f"chi-square, {v}",method_reported=meth,exact_stat="chisq" if meth=="asymptotic" else "",counts=c,reported_p=p,reported_statistic=st,data_source=ds or f"table {tab}, derived: negative = group n minus positive",reconstruction_note=rn or "negative = group n minus positive",notes=note,method_quote=q,method_quote_location=l)
    return d
T2=[("sex female/male",(77,31),(47,16),">0.05",(41,14),">0.05"),("age <=45 / >45",(24,84),(12,51),">0.05",(12,43),">0.05"),("tumor diameter <2.0 / >=2.0 cm",(31,77),(13,50),"<0.05",(11,44),"<0.05"),
("lymph node metastasis no/yes",(49,59),(20,43),"<0.01",(16,39),"<0.01"),("surrounding tissue invasion no/yes",(49,59),(21,42),"<0.01",(17,38),"<0.01"),("gallstones no/yes",(50,58),(24,36),"<0.05",(22,33),">0.05")]
NEW=[]
for v,(n1,n2),(a,b),pa,(c,d),pc in T2:
    for mk,x,y,p in (("p-ERK1/2",a,b,pa),("PI3-K",c,d,pc)):
        if mk=="p-ERK1/2" and v.startswith("gallstones"):
            NEW.append(r(None,[[x,n1-x],[39,n2-39]],p,2,ds="rebuilt: a printed cell is a typo (it disagrees with its percentage); counts from the percentage",rn="gallstones yes printed '36(67.2)'; 36/58 is 62.1%; 67.2% of 58 is 39 (unique), and 24 + 39 = 63 positive cases as in the other rows",note="rows: no, yes; columns: positive, negative",tr=f"chi-square, {mk} positive/negative by {v}, gallbladder adenocarcinoma (n = 108)"))
        else:
            NEW.append(r(None,[[x,n1-x],[y,n2-y]],p,2,note="rows: first level, second level; columns: positive, negative",tr=f"chi-square, {mk} positive/negative by {v}, gallbladder adenocarcinoma (n = 108)"))
P=[(9,3,2),(29,12,10),(29,18,16),(30,25,23),(11,5,4)]
FT="*Comparison of adenoma lesions and poorly-differentiated adenocarcinomas, PpERK = 0.08, PPI3-K = 0.05, comparison of the well-differentiated and poorly-differentiated, χ2pERK = 11.10, P < 0.01; χ2PI3-K = 10.65, P < 0.01."
for k,mk in ((1,"p-ERK1/2"),(2,"PI3-K")):
    NEW.append(r(None,[[x[k] for x in P],[x[0]-x[k] for x in P]],"<0.01",3,note="rows: positive, negative; columns: adenoma canceration, well-, moderately-, poorly-differentiated, mucous adenoma",tr=f"chi-square, {mk} positive/negative by pathology type (5 classes), gallbladder adenocarcinoma"))
NEW.append(r(None,[[12,17],[25,5]],"< 0.01",3,st="χ2=11.10",q=M+" | "+FT,l="methods|table footnote",note="rows: well-differentiated (n = 29), poorly-differentiated (n = 30); columns: positive, negative",tr="chi-square, p-ERK1/2 positive/negative, well- vs poorly-differentiated adenocarcinoma (Table 3 footnote)"))
NEW.append(r(None,[[10,19],[23,7]],"< 0.01",3,st="χ2=10.65",q=M+" | "+FT,l="methods|table footnote",note="rows: well-differentiated (n = 29), poorly-differentiated (n = 30); columns: positive, negative",tr="chi-square, PI3-K positive/negative, well- vs poorly-differentiated adenocarcinoma (Table 3 footnote)"))
NOTE_A="rows: adenoma canceration (n = 9), poorly-differentiated (n = 30); columns: positive, negative. 'Adenoma lesions' read as the adenoma canceration row; the printed p does not fit this layout (Fisher gives about 0.005-0.008), so the layout is not certain"
NEW.append(r(None,[[3,6],[25,5]],"0.08",3,meth="unspecified",q=M+" | "+F+" | *Comparison of adenoma lesions and poorly-differentiated adenocarcinomas, PpERK = 0.08, PPI3-K = 0.05, ...",l="methods|table footnote",note=NOTE_A,tr="chi-square or Fisher exact (not stated), p-ERK1/2 positive/negative, adenoma lesions vs poorly-differentiated adenocarcinoma (Table 3 footnote)"))
NEW.append(r(None,[[2,7],[23,7]],"0.05",3,meth="unspecified",q=M+" | "+F+" | *Comparison of adenoma lesions and poorly-differentiated adenocarcinomas, PpERK = 0.08, PPI3-K = 0.05, ...",l="methods|table footnote",note=NOTE_A,tr="chi-square or Fisher exact (not stated), PI3-K positive/negative, adenoma lesions vs poorly-differentiated adenocarcinoma (Table 3 footnote)"))
