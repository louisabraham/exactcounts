P(757,'microbiology (antimicrobial resistance, P. aeruginosa)','counts',30,30,'Table 4 (15 tests, 7 departments) and Table 5 (15 tests, 5 age groups): resistant counts rebuilt from n and one-decimal percentages; every rebuilt table gives the printed X2 exactly; trend chi-square tests of Table 3 not in scope')
import json
q="The R × C chi-square test was used to compare drug resistance rates between the groups, and Fisher’s precision probability test was applied when necessary."
cols={'T4':'internal medicine, surgery, gynaecology and obstetrics, pediatrics, outpatient and emergency, critical care, others','T5':'elderly, middle-aged, young, child, newborn'}
for name,drug,ns,ks,x2,p,ok in json.load(open('/private/tmp/claude-502/-Users-louis-code-fast-multinomial/f33bcc18-8af3-41af-8611-853149f8a83b/scratchpad/a4/t757.json')):
    grp='department (7 groups)' if name=='T4' else 'age group (5 groups)'
    R("R x C chi-square test, resistance to "+drug+" by "+grp+f" (2x{len(ns)})",[ks,[a-b for a,b in zip(ns,ks)]],p,stat="X2="+x2,
      ds=('table 4' if name=='T4' else 'table 5')+', rebuilt from percentages',recon='resistant = n x R% (one decimal, a value such as (13) read as 13.0); each value is the only integer that gives the printed percentage; the rebuilt table gives the printed X2',
      notes="rows: resistant / not resistant; columns: "+cols[name]+"; isolates, not patients",q=q,ql='methods')
