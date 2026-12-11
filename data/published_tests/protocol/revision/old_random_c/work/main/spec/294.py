q="Descriptive statistics and chi-square tests were done to show baseline characteristics and the presence or absence of associations between predictors and HBV respectively."
QUOTES={f"random_pmc-294-{i}":(q,"methods") for i in range(1,7)}
rows=[("occupation (employed / unemployed)",[54,55],[159,168],"0.03","0.87",1),
("multiple sexual partners (yes / no)",[33,76],[62,265],"6.14","0.013",2),("tattoo on the body (yes / no)",[19,90],[52,275],"0.14","0.708",2),
("gum tattooing (yes / no)",[76,33],[265,62],"0.23","0.633",2),("history of IV drug use (yes / no)",[64,45],[158,169],"3.54","0.06",2),
("history of STI (yes / no)",[59,50],[100,227],"19.6","0.00",2),("history of blood transfusion (yes / no)",[12,97],[33,294],"0.074","0.79",2),
("history of surgical procedure (yes / no)",[13,96],[48,279],"0.52","0.473",2),("history of tooth extraction (yes / no)",[26,83],[73,254],"0.11","0.74",2),
("history of hospital admission (yes / no)",[76,33],[134,193],"27.06","0.000",2),("history of abortion (yes / no)",[15,94],[57,270],"0.79","0.372",2),
("traditional delivery care (yes / no)",[44,65],[52,275],"28.5","0.000",2),("family with HBV (yes / no)",[42,67],[49,278],"27.45","0.000",2),
("baseline viral load (<=1000 / >1000)",[73,36],[257,70],"5.99","0.014",3),("current viral load (<=1000 / >1000)",[70,39],[296,31],"41.9","0.000",3),
("baseline CD4 count (4 levels)",[33,27,16,33],[66,49,52,160],"14.7","0.002",3),("current CD4 count (4 levels)",[32,30,25,22],[96,37,42,152],"33.56","0.000",3),
("duration on ART (<10 / >10 months)",[23,86],[29,298],"11.65","0.001",3),("baseline WHO staging (pre-advanced / advanced)",[61,48],[249,78],"16.21","0.000",3),
("current WHO staging (pre-advanced / advanced)",[66,43],[270,57],"22.42","0.000",3),("presence of OIs (yes / no)",[37,72],[65,262],"9.03","0.003",3),
("baseline OIs (infection / no infection)",[35,74],[57,270],"10.58","0.001",3),("current OIs (infection / no infection)",[86,23],[289,38],"6.11","0.013",3),
("RH factor (+ / -)",[100,9],[296,31],"0.15","0.702",3),("baseline Hgb level (normal / anaemia)",[54,55],[255,72],"32.03","0.000",3),
("current Hgb level (normal / anemia)",[99,10],[304,33],"0.54","0.464",3)]
NEW=[]
for name,a,b,x,p,t in rows:
    nt="rows: cases (HBV+) / controls"
    if name.startswith("gum"): nt+="; gum tattooing counts are the same as multiple sexual partners (swapped yes/no), printed X2 differs"
    if name.startswith("current CD4"): nt+="; control percentages (29.4, 11.3, 46.5, 12.8) do not match the control counts"
    if name.startswith("current Hgb"): nt+="; controls sum to 337, not 327 (33 printed with 7.1%)"
    NEW.append(dict(method_reported="asymptotic",exact_stat="chisq",test_reported=f"chi-square, {name} cases vs controls",counts=[a,b],reported_statistic=f"X2={x}",reported_p=p,
        data_source=f"Table {t}, exact",notes=nt,method_quote=q,method_quote_location="methods"))
UNCAP=(6,32,"Table 1 occupation; Table 2: 12 factors; Table 3: 13 factors")
NOTE="Table 2: gum tattooing repeats the counts of multiple sexual partners with yes/no swapped, but a different X2 (0.23 vs 6.14). Table 3: current CD4 control percentages do not match the counts; current Hgb controls sum to 337. Recorded as printed."
