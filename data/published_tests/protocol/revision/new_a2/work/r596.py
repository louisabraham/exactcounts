P=dict(status='counts',field='neurology / psychiatry (dementia with Lewy bodies)',ntc='26',nwc='26',meth='exact',stat='prob',sw='SAS ver. 9.4',
 note='Table 1: psychiatry (134), geriatrics (65), neurology (49) groups, Fisher exact; unknown levels kept as printed, empty levels dropped; Tables 2-3: overall chi-square on the 6 domains with answers (sensory 0/0 and invalid answers excluded; this layout reproduces the printed 0.116); per-group residual tests not in scope',
 q='p -value: In three-group (P-, G-, and N- group) comparisons, one-way analysis of variance was used for continuous data, and Fisher’s exact test was used for frequencies and percentages',ql='table footnote')
N=[134,65,49]; R=[]
def rxc(lab,lv,rows,p):
    keep=[i for i,r in enumerate(rows) if sum(r)>0]
    c=[[rows[i][g] for i in keep] for g in range(3)]
    R.append(dict(fam='contingency_rxc',test=f"Fisher's exact test, {lab} ({', '.join(lv[i] for i in keep)}), P vs G vs N group (3x{len(keep)})",counts=c,p=p,ds='table 1, exact',
      notes='rows: P-group, G-group, N-group; columns: '+', '.join(lv[i] for i in keep)))
R.append(dict(test="Fisher's exact test, patient sex (M/F), P vs G vs N group (2x3)",counts=[[66,25,31],[68,40,18]],p='0.032',ds='table 1, exact',notes='rows: male / female; columns: P, G, N group'))
rxc('institute',['university hospital','non-university hospital','clinic'],[[66,20,37],[38,1,12],[30,44,0]],'< 0.001')
rxc('initial symptom domain',['cognitive','parkinsonism','psychiatric','eating','sleep','autonomic','sensory','unknown'],[[52,38,6],[8,0,30],[45,10,10],[1,0,0],[18,12,2],[2,4,1],[6,1,0],[2,0,0]],'< 0.001')
rxc('time since initial symptom onset',['<0.5 y','0.5-1 y','1-3 y','3-5 y','>5 y','unknown'],[[2,1,4],[9,14,3],[29,16,12],[38,15,10],[49,18,18],[7,1,2]],'0.059')
for lab,y,p in [('symptom domain: cognitive impairment',[133,65,24],'< 0.001'),('symptom domain: parkinsonism',[102,46,43],'0.096'),('symptom domain: psychiatric symptoms',[116,57,38],'0.250'),
 ('symptom domain: eating behavior-related problems',[35,24,7],'0.025'),('symptom domain: sleep-related disorder',[59,19,13],'0.033'),('symptom domain: autonomic dysfunction',[64,30,12],'0.015'),
 ('symptom domain: sensory disorder',[16,4,7],'0.327'),('cholinesterase inhibitor',[119,59,14],'< 0.001'),('memantine',[19,17,9],'0.121'),('levodopa',[47,10,40],'< 0.001'),
 ('zonisamide',[9,3,4],'0.735'),('dopamine agonist',[7,3,7],'0.070'),('anticholinergics',[3,0,0],'0.275'),('antipsychotics',[29,4,1],'< 0.001'),('yokukansan',[20,22,2],'< 0.001'),
 ('other CNS drugs',[37,11,8],'0.121'),('anti-constipation drugs',[24,10,6],'0.642'),('anti-dysuria drugs',[7,4,4],'0.761'),('caregiver living with the patient',[108,49,43],'0.254')]:
    R.append(dict(test=f"Fisher's exact test, {lab}, P vs G vs N group (2x3)",counts=yn(y,N),p=p,ds='table 1, derived: n minus yes',notes='rows: yes / no; columns: P, G, N group'))
R.append(dict(test="Fisher's exact test, caregiver sex (M/F), P vs G vs N group (2x3)",counts=[[32,23,16],[102,42,33]],p='0.190',ds='table 1, exact',notes='rows: male / female caregiver; columns: P, G, N group'))
QC='p -value (all groups): chi-squared test; p -value (P-, G-, and N- group): residual analysis'
R.append(dict(fam='contingency_rxc',stat='chisq',meth='asymptotic',test='chi-squared test, symptom domain causing the patient the most distress (6 domains with answers), P vs G vs N group (3x6)',
  counts=[[22,19,11,2,8,15],[11,8,5,1,2,12],[5,19,2,2,3,6]],p='0.116',ds='table 2, exact',notes='rows: P, G, N group; columns: cognitive, parkinsonism, psychiatric, eating, sleep, autonomic; sensory (0) and invalid answers excluded',q=QC,ql='table footnote'))
R.append(dict(fam='contingency_rxc',stat='chisq',meth='asymptotic',test='chi-squared test, symptom domain causing the caregiver the most distress (6 domains with answers), P vs G vs N group (3x6)',
  counts=[[23,14,34,3,6,4],[25,0,12,1,4,6],[3,17,6,1,3,8]],p='< 0.001',ds='table 3, exact',notes='rows: P, G, N group; columns: cognitive, parkinsonism, psychiatric, eating, sleep, autonomic; sensory (0) and invalid answers excluded',q=QC,ql='table footnote'))
