M="Categorical variables were expressed as numbers (percentages) and analyzed with the chi-square or Fisher’s exact test, as appropriate."
F1="Categorical variables are presented as number (%) and analyzed with the chi-square or Fisher’s exact test."
F2="Categorical variables are presented as number (percentage) and compared using the chi-square test or Fisher’s exact test, as appropriate."
BASE=dict(field="medicine (anesthesiology, RCT)",doi="10.2147/dddt.s573714",citation="Wang et al. 2026",journal="Drug Des Devel Ther",year="2026",test_family="contingency_2xk",software_reported="SPSS 30.0; GraphPad Prism 10.1.2",method_reported="asymptotic",exact_stat="chisq")
G="rows: PCS (n=60) / CS (n=60); "
def t(var,c,st,p,src,cols,q,loc,extra="",meth="asymptotic",es="chisq",ds=None):
    k=len(c[0])
    return dict(test_reported=("Chi-square test" if meth=="asymptotic" else "Chi-square or Fisher exact test (as appropriate)")+f", {var}, PCS vs CS (2x{k})",counts=c,reported_statistic=st,reported_p=p,data_source=ds or src,notes=G+"columns: "+cols+extra,method_quote=q,method_quote_location=loc,method_reported=meth,exact_stat=es)
d2="derived: n minus yes"
R=[
t("optimal sedation maintained (primary outcome)",[[60,0],[53,7]],"","< 0.05",None,"yes / no (derived)",M,"methods","; no statistic printed; the test is not stated per row",meth="unspecified",es="prob",ds="results text, derived: 60/60 and 53/60"),
t("intraoperative hypotension",[[6,54],[14,46]],"x2=3.840","0.050",None,"yes / no (derived)",M+"|"+F2,"methods|table footnote","; x2 printed for this row; abstract also gives P = 0.050",ds="table 2, "+d2),
t("sex",[[17,43],[25,35]],"x2=2.344","0.126","table 1, exact","men / women",M+"|"+F1,"methods|table footnote","; x2 printed"),
t("ASA status",[[42,18],[38,22]],"x2=0.600","0.439","table 1, exact","II / III",M+"|"+F1,"methods|table footnote","; x2 printed"),
t("surgical procedure",[[43,10,7],[45,10,5]],"x2=5.905","0.206","table 1, exact","TKA / THA / arthroscopy",M+"|"+F1,"methods|table footnote","; x2 printed; x2=5.905 does not look consistent with the counts"),
t("frailty status",[[5,40,15],[9,41,10]],"x2=2.155","0.340","table 1, exact","robust / pre-frail / frail",M+"|"+F1,"methods|table footnote","; x2 printed"),
t("intraoperative nausea and vomiting",[[3,57],[7,53]],"x2=0.982","0.322",None,"yes / no (derived)",M+"|"+F2,"methods|table footnote","; x2 printed",ds="table 2, "+d2),
t("intraoperative cough and hiccup",[[7,53],[10,50]],"x2=0.617","0.432",None,"yes / no (derived)",M+"|"+F2,"methods|table footnote","; x2 printed",ds="table 2, "+d2),
t("intraoperative hypoxia",[[14,46],[20,40]],"x2=1.477","0.224",None,"yes / no (derived)",M+"|"+F2,"methods|table footnote","; x2 printed",ds="table 2, "+d2),
t("intraoperative bradycardia",[[1,59],[3,57]],"x2=0.259","0.611",None,"yes / no (derived)",M+"|"+F2,"methods|table footnote","; x2 printed",ds="table 2, "+d2),
t("intraoperative agitation",[[0,60],[2,58]],"","0.496",None,"yes / no (derived)",M+"|"+F2,"methods|table footnote","; no statistic printed (probably Fisher)",meth="unspecified",es="prob",ds="table 2, "+d2),
t("postoperative nausea and vomiting",[[5,55],[8,52]],"x2=0.776","0.378",None,"yes / no (derived)",M+"|"+F2,"methods|table footnote","; x2 printed",ds="table 2, "+d2),
t("postoperative dizziness and headache",[[4,56],[3,57]],"x2=0.000","1.000",None,"yes / no (derived)",M+"|"+F2,"methods|table footnote","; x2 printed",ds="table 2, "+d2),
t("postoperative drowsiness",[[5,55],[12,48]],"x2=3.358","0.067",None,"yes / no (derived)",M+"|"+F2,"methods|table footnote","; x2 printed",ds="table 2, "+d2),
t("postoperative delirium",[[0,60],[1,59]],"","1.000",None,"yes / no (derived)",M+"|"+F2,"methods|table footnote","; no statistic printed (probably Fisher)",meth="unspecified",es="prob",ds="table 2, "+d2),
t("would choose again",[[50,10],[44,16]],"x2=1.768","0.184","table 3, exact","yes / no",M+"|"+F1,"methods|table footnote","; x2 printed"),
t("sedation status",[[0,60,0],[3,53,4]],"x2=6.746","0.013","table 3, exact","insufficient / adequate / excessive",M+"|"+F1,"methods|table footnote","; x2 printed"),
]
