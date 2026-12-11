P=dict(status='counts',field='neurology (vestibular disorders, MRI)',ntc='~60',nwc='~60',note='Tables 1-2 give only significance symbols per group cell; a symbol on both cells of a pair (VM-MD, dVM-dMD, pVM-pMD) read as a significant pairwise test (interpretation); comparisons with HP not recorded (pair not clear); Table 3 signed-rank tests not in scope',
 sw='MATLAB R2021a')
R=[]
Q1='* Chi-Square test [:], or rank-sum test [::] for VM-versus-MD-versus-HP, where p<0.05, or ♦ if p<0.005.'
Q2='* Rank-sum test for VM - versus - MD - versus-NVNP, where p<0.05, or ✦ if p<0.005.'
Qm="The Wilcoxon rank-sum test ‘ranksum.m’ was used to examine group differences and group-specific i MRI ES patterns, and the signed-rank test ‘signrank.m’ was used to examine paired differences."
S={'h':('<0.005 (symbol)',''),'l':('<0.05 (symbol)',''),'n':('n.s. (no symbol)','false')}
pairs=[('VM','MD',75,75),('dVM','dMD',35,35),('pVM','pMD',40,40)]
# rows: label, [(a,b) per pair], marks per pair
t1=[('gender (F:M)',None,[((49,26),(36,39)),((27,8),(14,21)),((22,18),(22,18))],'lhn'),
('VM headache',1,[(50,1),(30,0),(20,1)],'hhh'),
('history of migraine',1,[(36,1),(25,1),(11,0)],'hhh'),
('MD ear symptoms',1,[(3,63),(0,33),(3,30)],'hhh'),
('MD ipsilateral',1,[(3,61),(0,33),(3,28)],'hhh'),
('CEMD (central eye movement disorder)',1,[(24,7),(10,1),(14,6)],'hhl'),
('PEMD (peripheral eye movement disorder)',1,[(11,40),(2,21),(9,19)],'hhl'),
('SVV deviation',1,[(8,21),(1,12),(7,9)],'lhn'),
('HIT gain ipsilateral <0.8',1,[(19,35),(9,21),(10,14)],'lhn'),
('caloric stimulation ipsilateral <5 deg/s',1,[(18,37),(7,17),(11,20)],'hll'),
('PTA MD-typical ipsilateral',1,[(0,41),(0,29),(0,12)],'hhh')]
for lab,binary,vals,marks in t1:
    for (g1,g2,n1,n2),v,m in zip(pairs,vals,marks):
        p,sig=S[m]
        if binary is None: c=[list(v[0]),list(v[1])]; ds='table 1, exact'; nt='rows: '+g1+' / '+g2+'; columns: female / male'
        else: c=[[v[0],n1-v[0]],[v[1],n2-v[1]]]; ds='table 1, derived: n minus yes'; nt='rows: '+g1+' / '+g2+'; columns: yes / no'
        R.append(dict(test=f'Chi-Square test, {lab}, {g1} vs {g2} (2x2, pairwise reading of the symbols)',counts=c,p=p,sig=sig,ds=ds,
          notes=nt+'; significance symbols only; the pair is read from the symbols on both cells (interpretation); symbol type does not always match the footnote',q=Q1,ql='table footnote'))
t2=[('endolymphatic hydrops (EH), inner ear, ipsilateral',[(23,60),(8,31),(15,29)]),
('EH, cochlea, ipsilateral',[(15,51),(6,27),(9,24)]),
('EH, vestibulum, ipsilateral',[(19,50),(8,27),(11,23)])]
for lab,vals in t2:
    for (g1,g2,n1,n2),v in zip(pairs,vals):
        R.append(dict(fam='rank_ties',stat='mwu',test=f'Wilcoxon rank-sum test, {lab} (yes/no), {g1} vs {g2} (pairwise reading of the symbols)',
          counts=[[n1-v[0],v[0]],[n2-v[1],v[1]]],p='<0.005 (symbol)',ds='table 2, derived: n minus EH',
          notes=f'binary outcome tested by rank-sum per the table footnote; per-level counts [no EH, EH]; rows: {g1} / {g2}; significance symbols only; pair read from the symbols (interpretation)',
          q=Q2+'|'+Qm,ql='table footnote|methods'))
