P=dict(status='no_counts',field='HIV care (discrete choice experiment)',ntc='~15',nwc='0',meth='exact',
 note='Fisher exact tests, 6 respondents who always opted out vs everyone else, on the covariates of Table 1; only "no significant differences" printed; sizes rows assume the Table 1 covariates and their N',
 q='We examined the characteristics of those who always selected the opt-out option to investigate whether they differed from the study population at large; potential differences among categorical covariates were compared using Fisher exact test.',ql='methods')
R=[]
for k,n,ns,lab in [(3,370,4,'site, age group, housing, HIV care visits'),(2,370,2,'Spanish administration, engagement status'),(4,370,3,'race, gender, education'),(4,367,1,'sexual orientation'),(4,365,1,'financial situation'),
 (3,357,1,'health literacy'),(2,359,1,'currently on HIV medication'),(2,368,1,'stimulant or opiate use'),(3,341,1,'most recent viral load')]:
    R.append(dict(cp='false',test=f'Fisher exact test, opted out of all choice sets (n=6) vs others, {lab} (2x{k})',kp=str(k),rp='2',np=str(n),nsame=str(ns),da='not stated',
      notes='counts not printed; result only "no significant differences"; covariates and N assumed from Table 1'))
