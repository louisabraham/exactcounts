M="Patient characteristics were compared between first-line ICI or TKI receipt with or without known ABT use (in the 3 months before and after ICI or TKI initiation) separately, using analysis of variance and chi-square tests."
BASE=dict(field="medicine (oncology, renal cell carcinoma)",doi="10.1200/op-25-00963",citation="Braun et al. 2026",journal="JCO Oncol Pract",year="2026",test_family="contingency_2xk",software_reported="not stated",method_reported="asymptotic",exact_stat="chisq",method_quote=M+"|Pearson’s chi-square test.",method_quote_location="methods|table footnote")
C=dict(sex=["female","male"],stage=["I-III","IV","unknown/other"],race=["White","Asian","Black","Hispanic or Latino","other","unknown"],insurance=["commercial","Medicaid","Medicare","Medicare/commercial","other","unknown"],IMDC=["favorable","intermediate","poor","poor/intermediate","unknown"],surgery=["no","yes"],ECOG=["0","1","2","3","4","unknown"],ABT=["no","yes"],metastasis=["no","yes"],smoking=["no history","history","unknown"])
NAME=dict(sex="sex",stage="stage at diagnosis",race="race",insurance="insurance type",IMDC="IMDC risk category",surgery="surgery",ECOG="ECOG status",ABT="antibiotic exposure",metastasis="metastasis within 1 month of diagnosis",smoking="smoking history")
R=[]
def tab(tabname,lab,rowsdesc,items):
    for v,c,p,*ex in items:
        d=dict(test_reported=f"Pearson chi-square test, {NAME[v]}, {lab} (2x{len(c[0])})",counts=c,reported_p=p,data_source=f"{tabname}, exact",notes=f"rows: {rowsdesc}; columns: {', '.join(C[v])}"+(ex[0] if ex else ""))
        if v=="smoking" and tabname=="table A4 (ICI)":
            d.update(test_reported=f"Fisher exact test, {NAME[v]}, {lab} (2x3)",method_reported="exact",exact_stat="prob",method_quote=M+"|Fischer’s exact test.",notes=d["notes"]+"; footnote c (Fischer's exact test)")
        R.append(d)
tab("table A2","TKI vs ICI","TKI (N=3,453) / ICI (N=1,784)",[
("sex",[[1046,2407],[504,1280]],".1"),("stage",[[1463,1893,97],[749,984,51]],"1"),
("race",[[2327,43,280,242,311,250],[1146,23,121,120,194,180]],".001"),
("insurance",[[1076,145,612,561,411,648],[749,74,278,298,253,132]],"<.001"),
("IMDC",[[204,712,440,1226,871],[174,566,269,512,263]],"<.001"),
("surgery",[[1204,2249],[755,1029]],"<.001"),
("ECOG",[[819,820,317,94,7,1396],[607,542,179,42,2,412]],"<.001"),
("ABT",[[2874,579],[1429,355]],".005"),("metastasis",[[1568,1884],[808,976]],".9")])
tab("table A3","no antibiotics vs antibiotics","no ABT (N=4,303) / ABT (N=934)",[
("sex",[[1229,3074],[321,613]],"<.001"),("stage",[[1844,2334,125],[368,543,23]],".09"),
("race",[[2815,55,328,311,432,362],[658,11,73,51,73,68]],".04"),
("insurance",[[1471,174,711,738,558,651],[354,45,179,121,106,129]],".003"),
("IMDC",[[318,1055,554,1403,973],[60,223,155,335,161]],"<.001"),
("surgery",[[1597,2706],[362,572]],".3"),
("ECOG",[[1191,1113,398,108,7,1486],[235,249,98,28,2,322]],".5"),
("smoking",[[1788,2491,24],[362,561,11]],".039","; ABT row sums to 934, no-ABT row to 4,303")])
tab("table A4 (ICI)","ICI patients, no antibiotics vs antibiotics","no ABT (N=1,429) / ABT (N=355)",[
("sex",[[386,1043],[118,237]],".023"),("stage",[[615,777,37],[134,207,14]],".1"),
("race",[[903,19,96,100,165,146],[243,4,25,20,29,34]],".4"),
("insurance",[[597,58,203,251,210,110],[152,16,75,47,43,22]],".01"),
("IMDC",[[45,463,211,397,213],[29,103,58,115,50]],".3","; no-ABT favorable printed 45 (10); the row sums to 1,329, not 1,429 (145 would fit); copied as printed"),
("surgery",[[598,831],[157,198]],".4"),
("ECOG",[[507,428,143,33,1,317],[100,114,36,9,1,95]],".5"),
("smoking",[[601,825,3],[139,215,1]],".5")])
tab("table A4 (TKI)","TKI patients, no antibiotics vs antibiotics","no ABT (N=2,874) / ABT (N=576)",[
("sex",[[843,2031],[203,376]],".008","; ABT row sums to 579, header N = 576"),("stage",[[1229,1557,88],[234,336,9]],".052"),
("race",[[1912,36,232,211,267,216],[415,7,48,31,44,34]],".2"),
("insurance",[[874,116,508,487,348,541],[202,29,104,74,63,107]],".079"),
("IMDC",[[173,592,343,1006,760],[31,120,97,220,111]],"<.001"),
("surgery",[[999,1875],[205,374]],".8"),
("ECOG",[[684,685,255,75,6,1169],[135,135,62,19,1,227]],".7"),
("smoking",[[1187,1666,21],[223,346,10]],".043")])
