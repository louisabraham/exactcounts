P=dict(status='counts',field='radiation oncology (brachytherapy)',ntc='16',nwc='16',meth='unspecified',stat='auto',
 note='elderly (N=21) vs younger (N=33); "Chi-square and Fisher exact tests" without a rule per row; 4 toxicity rows with 0 vs 0 (p = 1) counted, not recorded (empty column); Table 1 % of the elderly group do not match N=21 (78.3% for 18)',
 q='Statistical analyses were performed administrating frequency tables and to figure out the associations between variables, Chi-square and Fisher exact tests were used.',ql='methods')
R=[]
for lab,c,p in [('histologic grade (1, 2-3)',[[18,3],[28,5]],'0.74'),('LVI (present, absent)',[[3,18],[5,28]],'0.68'),('LND (performed, not performed)',[[13,8],[16,17]],'0.33'),('stage (1, 2)',[[4,17],[8,25]],'0.93')]:
    R.append(dict(test=f'Chi-square or Fisher exact test, {lab}, elderly vs younger (2x2)',counts=c,p=p,ds='table 1, exact',notes='rows: elderly (>60, N=21) / younger (<=60, N=33); columns: levels as listed; test per row not stated'))
for lab,a,b,p in [('vaginal acute toxicity immediately after',4,2,'0.25'),('vaginal acute toxicity at 1 month',2,2,'0.63'),('vaginal chronic toxicity at 4 months',2,8,'0.37'),('vaginal chronic toxicity at 8 months',2,11,'0.04*'),
 ('rectal acute toxicity immediately after',2,1,'0.42'),('urinary acute toxicity immediately after',7,6,'0.2'),('urinary acute toxicity at 1 month',3,2,'0.36'),('urinary chronic toxicity at 4 months',1,1,'1')]:
    R.append(dict(test=f'Chi-square or Fisher exact test, {lab}, elderly vs younger (2x2)',counts=[[a,21-a],[b,33-b]],p=p,ds='table 2, derived: N minus yes',notes='rows: elderly (N=21) / younger (N=33); columns: toxicity yes / no; test per row not stated'))
