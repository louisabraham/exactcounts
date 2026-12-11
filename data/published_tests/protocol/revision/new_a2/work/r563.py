P=dict(status='counts',field='dermatology / oncology (wound care pilot)',ntc='5',nwc='5',meth='exact',stat='prob',
 note='baseline (30 wounds) vs end of study (25 wounds), same patients (paired data) tested as independent groups; Table 2 pain and malodour print the same p (0.001474); strain number test (p < 0.001) read as Mann-Whitney from methods',
 q='The correlations between quantity features were analysed using Fisher-Freeman-Halton test or Fisher exact test.',ql='methods')
R=[]
for lab,c,p in [('necrotic tissue amount',[[13,6,2,9],[0,8,6,11]],'p = 0.000581'),('exudate level',[[15,8,7,0],[0,8,15,2]],'p = 0.000089'),('pain level',[[7,10,6,7],[0,8,8,9]],'p = 0.001474'),('malodour level',[[3,4,7,16],[0,3,3,19]],'p = 0.001474')]:
    R.append(dict(test=f'Fisher-Freeman-Halton test, {lab} (significant, moderate, low, lack), baseline vs end of study (2x4)',counts=c,p=p,ds='table 2, exact',notes='rows: baseline (n=30) / end (n=25); columns: significant, moderate, low, lack; same wounds (paired)'))
R.append(dict(fam='rank_ties',stat='mwu',meth='asymptotic',test='Mann-Whitney test, number of isolated bacterial strains per patient, baseline vs after 3 weeks',counts=[[0,0,6,12,12],[20,5,0,0,0]],p='p < 0.001',
  ds='tables 3 and 5, exact',notes='levels 0, 1, 2, 3, 4 strains; rows: baseline (n=30) / after 3 weeks (n=25); test per comparison not named in results, Mann-Whitney named in methods for the number of strains; paired data',
  q='The following quantity features were analysed: time of ulcer duration, patients’ body mass and BMI, number of strains isolated at the baseline and after 3 weeks of treatment. The above-mentioned features were analysed using non-parametric tests: Whitney-Mann test and Kruskal-Wallis test with multiple comparison.',ql='methods'))
