import json,sys
Q="Differences across categorical variables were assessed using chi-square tests (p < 0.05 considered significant)."
base=dict(field="physical therapy (NSAID practice survey)",doi=sys.argv[1],citation=sys.argv[2],journal=sys.argv[3],year=sys.argv[4],software_reported="SPSS 26.0",method_reported="asymptotic",exact_stat="chisq",test_family="gof_multinomial",method_quote=Q,method_quote_location="methods")
T=[("institution policy on NSAID discussions (no, yes, unsure)",[178,54,139],"χ2 = 65.02","< 0.001","results text, derived: unsure = 371 minus no minus yes"),
("follow the policy, among those with a policy (yes, no)",[51,3],"χ2 = 42.67","< 0.001","results text, derived: no = 54 minus 51"),
("discuss NSAID use with patients (yes, no)",[219,152],"χ2 = 12.10","< 0.001","results text, exact"),
("frequency of suggesting NSAID use (never, daily, rarely, weekly, monthly)",[176,97,51,38,9],"χ2 = 228.88","< 0.001","results text, exact"),
("assess contraindications before suggesting NSAIDs (yes, no)",[172,199],"χ2 = 1.97","0.161","results text, exact"),
("monitor side effects of long-term NSAIDs (yes, no)",[109,262],"χ2 = 63.10","< 0.001","results text, exact"),
("record discussions in clinical records (yes, no)",[111,260],"χ2 = 59.84","< 0.001","results text, exact"),
("include indications when discussing NSAIDs (yes, no)",[273,98],"χ2 = 82.55","< 0.001","results text, exact"),
("address drug interactions (no, yes)",[240,131],"χ2 = 82.55","< 0.001","results text, exact"),
("provide warnings/advice (yes, no)",[203,168],"χ2 = 3.30","0.069","results text, exact"),
("provide precautions (yes, no)",[179,192],"χ2 = 0.46","0.500","results text, exact"),
("provide contraindications (yes, no)",[170,201],"χ2 = 2.59","0.108","results text, exact"),
("provide side effects (yes, no)",[172,199],"χ2 = 1.97","0.161","results text, exact"),
("provide dosage information (yes, no)",[185,186],"χ2 = 0.003","0.959","results text, exact"),
("PTs should be able to prescribe NSAIDs (agree, disagree, uncertain)",[141,100,130],"χ2 = 7.28","0.026","results text, exact"),
("knowledge sufficient to advise on NSAIDs (insufficient, unsure, sufficient)",[230,97,44],"χ2 = 148.50","< 0.001","results text, derived: sufficient = 371 minus 230 minus 97")]
rows=[]
for name,c,x,p,ds in T:
    r=dict(base); r.update(test_reported=f"Chi-square test (one sample), {name}",counts=c,null_probs=[round(1/len(c),10)]*len(c) if len(c)!=3 else [1/3,1/3,1/3],reported_statistic=x,reported_p=p,data_source=ds,notes=f"one-sample chi-square, equal proportions; uniform null inferred: the printed χ2 fits a uniform null for the other rows; categories: {name.split('(')[-1].rstrip(')')}"+("; printed χ2 = 82.55 repeats the previous row; X2 vs uniform for these counts is 32.0" if c==[240,131] else "")+("; also printed as χ2 = 228.8" if c[0]==176 else ""))
    rows.append(r)
for i,r in enumerate(rows,1): r["id"]=f"random_pmc-b41-{i}"
json.dump(rows,open("work/w4/json/r41.json","w"),ensure_ascii=False,indent=0)
print(len(rows))
