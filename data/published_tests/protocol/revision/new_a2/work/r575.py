P=dict(status='counts',field='ophthalmology (vitreoretinal surgery)',ntc='54',nwc='54',
 note='chi-square on eyes: Table 1 TME (56) vs nTME (60); Tables 2-3 within each group (improvement vs not; LogMAR better vs worse than 20/200); test per row not stated (Mann-Whitney for continuous, chi-square for categorical); tamponade row recorded as the 3 printed levels',
 q='The Mann–Whitey U test and chi-square test were used to compare the data between the two groups, and repeated measures ANOVA and the Bonferroni correction were used to compare the changes in LogMAR and CMT in the group.',ql='methods')
R=[]
def blk(tb,g1,g2,n1,n2,rows):
    for lab,a,b,p in rows:
        if isinstance(a,tuple): c=[list(a),list(b)]; ds=f'table {tb}, exact'; cols='levels as printed'
        else: c=[[a,n1-a],[b,n2-b]]; ds=f'table {tb}, derived: n minus yes'; cols='yes / no'
        R.append(dict(test=f'Chi-square test, {lab}, {g1} vs {g2}',counts=c,p=p,ds=ds,notes=f'rows: {g1} (n={n1}) / {g2} (n={n2}); columns: {cols}'))
blk(1,'TME','nTME',56,60,[('sex (male/female)',(36,20),(36,24),'0.63'),('hypertension',34,43,'0.21'),('anticoagulant use',7,4,'0.45'),('lens status (IOL/phakia)',(3,53),(10,50),'0.10'),
 ('ocular hypertension',4,1,'0.32'),('vitreous hemorrhage',31,52,'<0.001'),('tractional retinal detachment',11,5,'0.13'),('adjunctive intravitreal anti-VEGF injection',16,11,'0.19'),
 ('retinal photocoagulation',39,46,'0.39'),('combined cataract surgery',49,36,'<0.001'),('retinal break',17,9,'0.079'),('tamponade (air/gas/silicon oil)',(18,8,1),(16,6,0),'0.54'),
 ('postoperative vitreous hemorrhage',13,14,'0.99'),('neovascular glaucoma',2,4,'0.40'),('cataract progression',1,4,'0.21'),('revitrectomy',8,5,'0.47'),
 ('postoperative intravitreal anti-VEGF injection',2,4,'0.74'),('subtenon steroid injection',10,3,'0.057')])
base=lambda v: [('sex (male/female)',)+v[0],('hypertension',)+v[1],('anticoagulant use',)+v[2],('lens status (IOL/phakia)',)+v[3],('ocular hypertension',)+v[4],
 ('vitreous hemorrhage',)+v[5],('tractional retinal detachment',)+v[6],('adjunctive intravitreal anti-VEGF injection',)+v[7],('retinal photocoagulation',)+v[8]]
blk(2,'TME improvement','TME no improvement',23,33,base([((12,11),(24,9),'0.19'),(16,18,'0.26'),(5,2,'0.18'),((0,23),(3,30),'0.25'),(1,3,'0.38'),(17,14,'0.019'),(6,5,'0.31'),(8,8,'0.58'),(14,25,'0.23')]))
blk(2,'nTME improvement','nTME no improvement',47,13,base([((27,20),(9,4),'0.65'),(33,10,'0.90'),(3,1,'0.64'),((12,35),(2,11),'0.69'),(1,0,'0.21'),(43,9,'0.037'),(4,1,'0.92'),(10,1,'0.06'),(36,10,'0.98')]))
blk(3,'TME better than 20/200','TME worse',40,16,base([((24,16),(12,4),'0.45'),(27,7,'0.18'),(4,3,'0.65'),((1,39),(2,14),'0.19'),(2,2,'0.57'),(24,7,'0.41'),(7,4,'0.52'),(11,5,'0.96'),(27,12,'0.58')]))
blk(3,'nTME better than 20/200','nTME worse',51,9,base([((30,21),(6,3),'0.66'),(36,6,'0.87'),(4,1,'0.74'),((8,43),(2,7),'0.63'),(0,1,'0.15'),(42,6,'0.53'),(3,2,'0.10'),(10,1,'0.89'),(40,6,'0.74')]))
