P=dict(status='counts',field='radiology / gynaecologic oncology',ntc='7',nwc='7',fam='rank_ties',stat='mwu',sw='SPSS version 23.0',
 note='Tables 1-2, SEC (N=37) vs EEC (N=25), institution 1; methods state that categorical variables were compared with the Mann-Whitney U test; grade row has no p; empty levels dropped',
 q='Categorical variables were reported as percentages and compared with the Mann−Whitney U test.',ql='methods')
R=[]
for lab,lv,a,b,p,tb in [('myometrial invasion',['<1/2','>=1/2'],[20,17],[22,3],'0.011*',1),('regional lymph node involvement',['no','yes'],[29,8],[22,3],'0.335',1),
 ('lymphovascular invasion',['no','yes'],[23,14],[19,6],'0.257',1),('complications',['no','yes'],[22,15],[18,7],'0.491',1),
 ('T2WI signal',['hypo','iso','hyper'],[3,12,22],[0,5,20],'0.122',2),('DWI signal',['iso','hyper'],[7,30],[12,13],'0.078',2),('enhancement type',['hypo','iso','hyper'],[26,7,4],[22,0,3],'0.273',2)]:
    R.append(dict(fam='rank_ties',stat='mwu',test=f'Mann-Whitney U test, {lab} ({", ".join(lv)}), SEC vs EEC',counts=[a,b],p=p,ds=f'table {tb}, '+('exact' if tb==2 else 'derived: N minus yes' if lab=='complications' else 'exact'),
      notes=f'per-level counts in order {", ".join(lv)}; rows: SEC (N=37) / EEC (N=25)'+('; empty level (hypointensity 0/0) dropped' if lab=='DWI signal' else '')))
