Q="To compare continuous variables, we used t-tests and to compare categorical variables, we used chi-square tests."
QUOTES={f"random_pmc-343-{j}":(Q,"methods") for j in range(1,7)}
NOTE="counts are survey-weighted and rounded (rows do not always sum to the total column); the test is likely design-based"
G={1:("hypertension yes (n = 3551) vs no (n = 9375)","table 1"),2:("hypertensive people, aware yes (n = 1508) vs no (n = 2043)","table 2"),3:("people taking antihypertensive drugs, controlled hypertension yes (n = 443) vs no (n = 870)","table 3")}
def r(t,v,c,p):
    g,tab=G[t]
    return dict(test_family="contingency_2xk",test_reported=f"chi-square (methods; survey weights used for all estimates), {g}, {v}",method_reported="asymptotic",exact_stat="chisq",counts=c,reported_p=p,data_source=f"{tab}, exact (weighted counts)",notes=NOTE+"; rows: yes group, no group; columns: categories in printed order",method_quote=Q,method_quote_location="methods")
NEW=[
 r(1,"place of residence urban/rural",[[1009,2542],[2533,6842]],"0.19"),
 r(1,"division of residence (8 classes)",[[730,234,666,474,252,503,473,220],[2366,484,1571,1113,815,1326,1079,621]],"< 0.001"),
 r(2,"age group (5 classes)",[[214,275,320,361,338],[524,460,379,319,362]],"< 0.001"),
 r(2,"gender female/male",[[1018,490],[1070,973]],"< 0.001"),
 r(2,"diabetes no/yes",[[1104,316],[1682,237]],"< 0.001"),
 r(2,"overweight/obesity no/yes",[[572,905],[1001,999]],"< 0.001"),
 r(2,"education level (4 classes)",[[524,456,369,158],[687,591,507,258]],"0.27"),
 r(2,"wealth quintile (5 classes)",[[190,232,295,333,458],[394,406,410,390,444]],"< 0.001"),
 r(2,"place of residence urban/rural",[[470,1037],[539,1505]],"0.006"),
 r(2,"division of residence (8 classes)",[[332,104,296,208,107,196,157,107],[398,130,370,266,145,307,316,112]],"0.005"),
 r(3,"age group (5 classes)",[[88,90,91,109,65],[75,145,196,219,235]],"< 0.001"),
 r(3,"gender female/male",[[310,133],[583,287]],"0.32"),
 r(3,"diabetes no/yes",[[330,82],[618,211]],"0.043"),
 r(3,"overweight/obesity no/yes",[[168,268],[318,533]],"0.67"),
 r(3,"education level (4 classes)",[[129,136,122,55],[338,258,197,76]],"0.007"),
 r(3,"wealth quintile (5 classes)",[[52,63,84,110,135],[110,129,179,179,272]],"0.66"),
 r(3,"place of residence urban/rural",[[150,293],[267,603]],"0.28"),
 r(3,"division of residence (8 classes)",[[98,32,114,44,48,34,35,39],[199,60,159,129,50,119,91,62]],"< 0.001"),
]
