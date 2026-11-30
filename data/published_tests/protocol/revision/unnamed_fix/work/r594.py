# Rank 594 (PMC acupoint catgut embedding trial). Table 12: abnormal laboratory values, ACE vs sham ACE, per-protocol.
# Methods name Fisher only for adverse events, ANCOVA for the changes of laboratory parameters, McNemar for blinding.
# The test of the Table 12 proportions is not named. Denominators are read from the printed % (each one unique).
# The p-values fit the Pearson chi-square (continuity-corrected when an expected count is small).
STATUS = 'counts'
D = [
 ('WBC','baseline',7,107,2,108,'0.169'),('WBC','16 weeks',4,96,1,99,'0.347'),
 ('NEU','baseline',2,107,3,108,'1.00'),('NEU','16 weeks',1,96,2,99,'1.00'),
 ('LYM','baseline',5,107,6,108,'0.769'),('LYM','16 weeks',2,96,5,99,'0.466'),
 ('RBC','baseline',20,107,17,108,'0.567'),('RBC','16 weeks',17,96,16,99,'0.773'),
 ('HGB','baseline',25,107,19,108,'0.294'),('HGB','16 weeks',22,96,20,99,'0.645'),
 ('PLT','baseline',6,107,3,108,'0.487'),('PLT','16 weeks',6,96,6,99,'0.956'),
 ('ALT','baseline',15,108,16,108,'0.846'),('ALT','16 weeks',14,98,9,99,'0.256'),
 ('AST','baseline',12,108,9,108,'0.491'),('AST','16 weeks',11,98,9,99,'0.620'),
 ('GGT','baseline',7,84,6,84,'0.773'),('GGT','16 weeks',5,93,9,97,'0.303'),
 ('ALP','baseline',4,84,7,84,'0.349'),('ALP','16 weeks',5,94,7,98,'0.602'),
 ('T-BIL','baseline',16,108,16,108,'1.000'),('T-BIL','16 weeks',14,97,15,98,'0.864'),
 ('BUN','baseline',4,108,6,108,'0.517'),('BUN','16 weeks',7,98,3,99,'0.322'),
 ('Cr','baseline',28,108,14,108,'0.016'),('Cr','16 weeks',21,98,15,99,'0.254'),
]
ROWS = [dict(var=f'abnormal {v} at {t} (abnormal / normal)', groups='ACE vs sham ACE', shape='2x2',
             counts=[[a, na - a], [b, nb - b]], p=p,
             src='table 12, derived (normal = denominator minus abnormal; denominators from the printed %, unique)',
             notes=f'rows: ACE (n={na}) / sham ACE (n={nb}); columns: abnormal / normal; per-protocol set; denominators read from the printed %; '
                   'test not named (methods name Fisher only for adverse events, ANCOVA for changes of laboratory parameters, McNemar for blinding)')
        for v, t, a, na, b, nb, p in D]
