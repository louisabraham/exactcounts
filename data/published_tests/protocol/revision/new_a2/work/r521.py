P=dict(status='counts',field='mycology / ecology',ntc='~110',nwc='~110',fam='gof_multinomial',
 note='weighted chi-squared GOF of OTU occurrence across 4 habitats and 5 hosts, expected = number of plant individuals examined (Table 2 Total row); only the 12 tests with a significance mark are recorded; it is not clear which unmarked OTUs were tested (55 OTUs, many singletons)',
 q='The biased occurrence of OTUs was tested using a weighted chi-squared test, in which the number of individuals collected was used as the expected occurrence.',ql='methods')
R=[]
H=[26,72,76,48]; S=[60,12,48,22,80]
def np_(w): return [round(x/sum(w),10) for x in w]
hab=[('Trimmatostroma sp. 1',[0,4,7,6],'**'),('Catenulifera sp.',[0,3,10,5],'**'),('Cistella sp.',[0,17,13,17],'**'),('Helotiales sp. 1',[0,2,9,0],'*'),('Lachnum sp. 1',[0,3,2,6],'**')]
host=[('Trimmatostroma sp. 1',[9,0,1,2,5],'*'),('Hyaloscypha leuconica',[5,0,0,0,1],'*'),('Hyaloscyphaceae sp. 2',[0,0,4,0,0],'*'),('Lachnum sp. 1',[2,4,1,0,4],'**'),
('Meliniomyces variabilis',[5,0,1,1,16],'*'),('Phialocephala fortinii sp. 2',[7,0,0,0,2],'**'),('Rhizoscyphus ericae sp. 1',[8,0,2,4,12],'*')]
for lab,c,m in hab:
    R.append(dict(fam='gof_multinomial',test=f'weighted chi-squared test, occurrence of {lab} across 4 habitat categories (pine shrub, east edge, west edge, open), expected from sampling points',
      counts=c,nullp=np_(H),p={'*':'<0.05 (*)','**':'<0.01 (**)'}[m],ds='table 2, exact',
      notes='null proportional to sampling points per habitat (26, 72, 76, 48; Total row of Table 2); only significance marks',q=P['q']+'|* p <0.05, ** p <0.01 (chi-squared test).',ql='methods|table footnote'))
for lab,c,m in host:
    R.append(dict(fam='gof_multinomial',test=f'weighted chi-squared test, occurrence of {lab} across 5 host species (A.n., D.l., E.n., L.p., V.v.), expected from plant individuals',
      counts=c,nullp=np_(S),p={'*':'<0.05 (*)','**':'<0.01 (**)'}[m],ds='table 2, exact',
      notes='null proportional to plant individuals per host (60, 12, 48, 22, 80; Total row of Table 2); only significance marks',q=P['q']+'|* p <0.05, ** p <0.01 (chi-squared test).',ql='methods|table footnote'))
