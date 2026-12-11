P=dict(status='counts',field='orthopaedics (paediatric ACL)',ntc='4',nwc='4',alt='one-sided',
 note='operated vs nonoperated leg of the same 33 patients (paired data), tested by chi-square; methods state 1-sided tests; Table 5 read as 2x2 tables with n=33 per leg (the printed .81 fits this layout)',
 q='Radiographic outcome was analyzed using the Student paired t test and the chi-square test.|Tests were 1-sided and were not adjusted for multiple comparisons.',ql='methods|methods')
R=[dict(test='Chi-square test (1-sided), leg length discrepancy >=10 mm, nonoperated vs operated leg (2x2)',counts=[[1,32],[8,25]],p='.01',alt='one-sided',ds='table 3, exact',notes='rows: nonoperated / operated leg; columns: >=10 mm / <10 mm; same patients (paired)',
  q='Radiographic outcome was analyzed using the Student paired t test and the chi-square test.|b Chi-square test used for comparison.',ql='methods|table footnote')]
for lab,a,b,p in [('femoral-tibial anatomic axis difference >=2 deg',17,16,'.81'),('tibial transcondylar angle difference >=2 deg (varus)',23,7,'<.01'),('femoral transcondylar angle difference >=2 deg (valgus)',27,2,'<.001')]:
    R.append(dict(test=f'Chi-square test (1-sided), {lab}, operated vs nonoperated knee (2x2)',counts=[[a,33-a],[b,33-b]],p=p,alt='one-sided',ds='table 5, derived: 33 patients minus n',
      notes='rows: operated / nonoperated knee; columns: >=2 deg / <2 deg; n=33 per leg assumed (layout read from the printed p = .81); paired data',
      q='Radiographic outcome was analyzed using the Student paired t test and the chi-square test.|b Significant difference between operated and nonoperated knees ( P < .05; chi-square test).',ql='methods|table footnote'))
