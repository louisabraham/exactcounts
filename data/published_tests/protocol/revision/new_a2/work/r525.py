P=dict(status='counts',field='cardiology (coronary physiology)',ntc='12',nwc='12',meth='unspecified',sw='SPSS 23.0',
 note='Table 1, no diabetes (N=544) vs diabetes (N=219); "Chi square or Fisher exact tests as appropriate"; McNemar and DeLong tests not in scope; volume and adenosine dose rows tested as means (t-test), not counted',
 q='Categorical variables are expressed as count and percentages and were compared with Chi square or Fisher exact tests as appropriate.',ql='methods')
N=[544,219]
R=[]
for lab,a,b,p in [('male',407,140,'0.003'),('smoking (current or past)',260,103,'0.85'),('hypertension',367,178,'<0.0001'),('dyslipidemia',334,174,'<0.0001'),
 ('family history of CAD',142,49,'0.28'),('renal dysfunction (eGFR < 60 ml/min)',47,27,'0.12'),('prior MI',131,67,'0.06'),('prior PCI',76,38,'0.24'),('peripheral vascular disease',20,14,'0.10')]:
    R.append(dict(test=f'Chi square or Fisher exact test as appropriate, {lab}, no diabetes vs diabetes (2x2)',counts=[[a,N[0]-a],[b,N[1]-b]],p=p,ds='table 1, derived: N minus yes',notes='rows: no diabetes / diabetes; columns: yes / no; test per row not stated'))
R.append(dict(test='Chi square or Fisher exact test as appropriate, clinical presentation (stable, ACS), no diabetes vs diabetes (2x2)',counts=[[431,113],[167,52]],p='0.37',ds='table 1, exact',notes='rows: no diabetes / diabetes; columns: stable / ACS; the test can also use the ACS subtypes (UA, NSTEMI, STEMI)'))
R.append(dict(test='Chi square or Fisher exact test as appropriate, coronary vessel (LM, LAD, LCx, RCA), no diabetes vs diabetes (2x4)',counts=[[17,330,95,102],[8,130,43,38]],p='0.86',ds='table 1, exact',notes='rows: no diabetes / diabetes; columns: left main, LAD, LCx, RCA'))
R.append(dict(test='Chi square or Fisher exact test as appropriate, contrast medium (8 agents), no diabetes vs diabetes (2x8)',counts=[[29,132,86,169,7,43,46,32],[11,57,20,58,1,26,22,24]],p='0.03',stat='prob',ds='table 1, exact',
  notes='rows: no diabetes / diabetes; columns: iobitridol, iodixanol, iohexol, iomeprol, iopamidol, iopromide, ioversol, ioxaglate; expected counts < 5 in one column, so exact_stat prob (Fisher) assumed'))
