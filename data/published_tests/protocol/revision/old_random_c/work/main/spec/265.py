m="Chi-square analysis was used for comparing categorical variables between the groups."
qa=m+" | or chi-square test (categorical variables)"
q4=m+" | Statistical evaluation chi-square test (categorical variables)."
QUOTES={f"random_pmc-265-{i}":(qa,"methods|table footnote") for i in range(1,7)}
N=179
def yn(name,a,b,p,tab,q,extra=""):
    return dict(method_reported="asymptotic",exact_stat="chisq",test_reported=f"chi-square, TRA vs TFA: {name}",counts=[[a,N-a],[b,N-b]],reported_p=p,data_source=f"{tab}, derived (no = n minus yes)",
                notes="rows: transradial (n=179) / transfemoral (n=179); columns: yes / no"+extra,method_quote=q,method_quote_location="methods|table footnote")
def ml(name,c1,c2,p,tab,cols,extra=""):
    return dict(method_reported="asymptotic",exact_stat="chisq",test_reported=f"chi-square, TRA vs TFA: {name}",counts=[c1,c2],reported_p=p,data_source=f"{tab}, exact",
                notes=f"rows: transradial (n=179) / transfemoral (n=179); columns: {cols}"+extra,method_quote=qa,method_quote_location="methods|table footnote")
NEW=[yn("history of MI",63,65,"0.825","table 1",qa),yn("history of stroke",2,4,"0.410","table 1",qa),
 ml("number of diseased vessels (1 / 2 / 3)",[105,57,17],[98,60,21],"0.532","table 1","1 / 2 / 3"),
 yn("previous CABG",29,42,"0.027","table 1",qa,"; marked significant in table"),yn("previous PCI",106,120,"0.125","table 1",qa),
 yn("chronic heart failure",6,8,"0.586","table 1",qa),yn("CKD",4,6,"0.521","table 1",qa),
 ml("target lesion (LAD / LCX / RCA)",[74,30,75],[74,30,75],"1","table 2","LAD / LCX / RCA"),
 yn("blunt stump",125,134,"0.288","table 2",qa),yn("moderate to severe calcification",128,141,"0.141","table 2",qa),
 yn("bending",68,102,"0.001","table 2",qa,"; marked significant in table"),yn("length > 20 mm",113,121,"0.454","table 2",qa),
 ml("collateral vessel (bridge / epicardial / septal)",[84,27,68],[90,27,62],"0.144","table 2","bridge / epicardial / septal"),
 ml("approach type (antegrade / retrograde)",[134,45],[125,54],"0.288","table 3","antegrade / retrograde"),
 yn("bilateral injection",144,152,"0.331","table 3",qa),
 yn("7F sheathless guide catheter",74,0,"<0.001","table 3",qa,"; the p is printed on the 7F sheathless row, below the 6F / 7F / 8F rows (27/152/0 vs 14/155/10); the p can belong to the 6F / 7F / 8F table"),
 yn("microcatheter",177,179,"0.156","table 3",qa),yn("stiff guidewires",153,140,"0.098","table 3",qa),
 yn("special technique: parallel wire",32,30,"0.890","table 3",qa),yn("special technique: reverse CART",14,42,"<0.001","table 3",qa),
 yn("special technique: parallel + CART",4,0,"0.054","table 3",qa),yn("special technique: parallel + reverse CART",6,14,"0.066","table 3",qa),
 yn("anchoring balloon",61,72,"0.190","table 3",qa),
 yn("in-hospital MACCE",4,8,"0.240","table 4",q4),yn("bleeding at the access site",2,3,"0.652","table 4",q4),
 yn("coronary perforation",1,3,"0.316","table 4",q4),yn("pericardial effusion",1,2,"0.536","table 4",q4),
 yn("pericardial tamponade",0,1,"0.317","table 4",q4),yn("stroke",0,1,"0.317","table 4",q4),yn("contrast-induced nephropathy",1,1,"1","table 4",q4)]
UNCAP=(6,36,"Tables 1-4: 30 more chi-square tests. Not recorded: procedural success (percent only), retry, in-hospital MI and death (0 vs 0, p = 1), transfusion and vascular operation (no p)")
NOTE="Table 3, guide catheter: the p (<0.001) is printed on the '7F sheathless' row (74 vs 0), below the 6F/7F/8F rows. Recorded as a 2 x 2 test on 7F sheathless; the p can belong to the 6F/7F/8F table. Rows with 0 vs 0 events (retry, MI, death) are not recorded."
