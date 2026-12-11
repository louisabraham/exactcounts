P=dict(status='counts',field='infectious diseases / neurology (TB meningitis)',ntc='9',nwc='9',meth='exact',stat='prob',sw='Stata/IC 12.1',
 note='Table 1, good (n=22) vs poor (n=18) outcome; Fisher exact named for categorical variables; BCG scar denominators 21 / 16 (from % and total 23/37)',
 q='We summarize categorical variables as frequency with proportion (n [%]), and compared them using Fisher’s exact test.',ql='methods')
R=[]
for lab,a,b,p in [('male gender',10,13,'0.088'),('seizures',3,7,'0.140'),('TB in the past',4,3,'1.000')]:
    R.append(dict(test=f'Fisher exact test, {lab}, good vs poor outcome (2x2)',counts=[[a,22-a],[b,18-b]],p=p,ds='table 1, derived: n minus yes',notes='rows: good outcome (n=22) / poor outcome (n=18); columns: yes / no'))
R.append(dict(test='Fisher exact test, BCG scar, good vs poor outcome (2x2)',counts=[[14,7],[9,7]],p='0.517',ds='table 1, derived: denominators 21 and 16 from 67% and 56% (total 23 of 37)',
  recon='14 (67) gives 21; 9 (56) gives 16; 21+16 = 37 and 23 (62) of 37 in the total column',notes='rows: good / poor outcome; columns: scar / no scar; 3 patients with missing data'))
for lab,a,b,p in [('focal neurological deficit',4,5,'0.705'),('cranial nerve palsy',7,8,'0.412')]:
    R.append(dict(test=f'Fisher exact test, {lab}, good vs poor outcome (2x2)',counts=[[a,22-a],[b,18-b]],p=p,ds='table 1, derived: n minus yes',notes='rows: good outcome (n=22) / poor outcome (n=18); columns: yes / no'))
R.append(dict(test='Fisher exact test, MRC grade (1, 2, 3), good vs poor outcome (2x3)',counts=[[7,10,5],[2,5,11]],p='0.05',ds='table 1, exact',notes='rows: good / poor outcome; columns: grade 1, 2, 3; MRC grade is ordinal but printed as n (%), so the categorical test (Fisher) is assumed'))
for lab,a,b,p in [('hydrocephalus',8,9,'0.385'),('CSF drainage procedures',4,8,'0.093')]:
    R.append(dict(test=f'Fisher exact test, {lab}, good vs poor outcome (2x2)',counts=[[a,22-a],[b,18-b]],p=p,ds='table 1, derived: n minus yes',notes='rows: good outcome (n=22) / poor outcome (n=18); columns: yes / no'))
