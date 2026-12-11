P=dict(status='counts',field='health services research (survey validation)',ntc='64',nwc='64',sw='SAS version 9.2',
 note='tables are images (read from src/img/572_*); Table 1 (hospitalization) and Table 3 (outpatient visits): chi-square of sensitivity and specificity across levels of 16 variables; counts = agreeing respondents and totals per level (derived: total minus agreeing); level totals do not always sum to the overall total (missing values)',
 q='Next, the initial logistic regression model comprised all variables which showed a p value at least <0.20 in the chi-square test, so that all possibly significantly contributing variables will not be missed.',ql='methods')
R=[]
V=[('gender',['male','female']),('age',['19-39','40-59','60+']),('marital status',['single','married with spouse','married without spouse']),('education (years)',['<6','7-9','10-12','>13']),
 ('type of insurance',['health insurance','public medical aid']),('hypertension',['not diagnosed','diagnosed']),('stroke',['not diagnosed','diagnosed']),('myocardial infarction',['not diagnosed','diagnosed']),
 ('arthritis',['not diagnosed','diagnosed']),('diabetes',['not diagnosed','diagnosed']),('medical checkup',['not done','done']),('smoking',['non-smoker','smoker']),('alcohol consumption',['non-drinker','drinker']),
 ('subjective health status',['(very) good','fair','(very) bad']),('necessary medical services',['not received','received']),('sadness or depression',['non-experienced','experienced'])]
T1=[([350,472],[627,873],'0.518',[4475,4885],[4640,5066],'0.924'),([128,286,408],[304,457,739],'<0.001',[2669,3700,2991],[2729,3820,3157],'<0.001'),
 ([48,570,198],[106,1034,350],'0.115',[1258,6421,1583],[1284,6655,1670],'<0.001'),([445,109,171,97],[771,176,340,211],'0.002',[3308,1129,3204,1716],[3487,1170,3291,1755],'<0.001'),
 ([726,92],[1344,143],'0.018',[8849,410],[9160,437],'0.003'),([566,255],[1069,430],'0.025',[7480,1880],[7726,1980],'<0.001'),([761,60],[1421,78],'<0.001',[9189,171],[9515,191],'<0.001'),
 ([794,27],[1462,37],'0.024',[9290,70],[9630,76],'0.042'),([651,170],[1220,279],'0.022',[8241,1119],[8510,1196],'<0.001'),([713,108],[1306,193],'0.722',[8768,592],[9077,629],'0.002'),
 ([317,504],[614,885],'0.042',[4223,5137],[4341,5365],'<0.001'),([659,161],[1206,292],'0.879',[6963,2391],[7231,2470],'0.241'),([545,276],[958,541],'0.028',[4689,4671],[4900,4806],'<0.001'),
 ([168,220,432],[422,419,657],'<0.001',[4328,3105,1926],[4420,3201,2085],'<0.001'),([698,123],[1290,209],'0.201',[8377,979],[8652,1051],'<0.001'),([669,151],[1264,234],'0.001',[8631,724],[8926,776],'<0.001')]
T3=[([771,1362],[1612,2484],'<0.001',[3205,2878],[3654,3451],'<0.001'),([261,648,1224],[666,1395,2035],'<0.001',[2203,2525,1355],[2225,2886,1869],'<0.001'),
 ([89,1444,584],[249,2854,957],'<0.001',[1066,4116,836],[1141,4831,1060],'<0.001'),([1251,280,410,191],[2113,497,967,516],'<0.001',[1615,709,2425,1332],[2142,848,2662,1451],'<0.001'),
 ([1909,212],[3729,330],'<0.001',[5834,176],[6776,250],'<0.001'),([1300,807],[2693,1363],'<0.001',[5368,694],[6066,1039],'<0.001'),([2006,101],[3898,158],'0.002',[5996,65],[6997,108],'<0.001'),
 ([2066,41],[4000,56],'0.001',[6034,29],[7049,56],'<0.001'),([1534,573],[3228,828],'<0.001',[5644,418],[6466,639],'<0.001'),([1786,321],[3576,480],'<0.001',[5859,203],[6766,339],'<0.001'),
 ([674,1433],[1494,2562],'<0.001',[3060,3003],[3442,3663],'<0.001'),([1719,388],[3310,745],'0.942',[4302,1754],[5098,2003],'0.001'),([1349,758],[2512,1544],'0.004',[2751,3313],[3323,3782],'<0.001'),
 ([446,648,1013],[1222,1318,1514],'<0.001',[3312,1943,808],[3601,2289,1215],'<0.001'),([1762,345],[3531,525],'<0.001',[5526,534],[6374,731],'<0.001'),([1785,320],[3539,513],'<0.001',[5692,369],[6612,493],'<0.001')]
for tb,T,what in [(1,T1,'hospitalization'),(3,T3,'outpatient visit')]:
    for (lab,lv),(sy,st,sp,py,pt,pp) in zip(V,T):
        for kind,y,tot,p in [('sensitivity',sy,st,sp),('specificity',py,pt,pp)]:
            R.append(dict(test=f'chi-square test, {kind} of self-reported {what} by {lab} ({", ".join(lv)}) (2x{len(lv)})',counts=yn(y,tot),p=p,
              ds=f'table {tb} (image), derived: total minus agreeing',notes=f'rows: agreeing / not agreeing self-report; columns: {", ".join(lv)}; values read from the table image'))
