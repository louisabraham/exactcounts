P = 'PMC10290386'
M = sent(P, r"Categorical data between two groups were compared using the chi-square test or Fisher.s exact test")
F = grab(P, r"The categorical data between two groups were compared with chi-square test or Fisher.s exact test\.")
Q = {'random_pmc-85-%d' % j: (M + "|" + F, 'methods|table footnote') for j in range(1, 7)}
T = "Chi-square test or Fisher exact test (not stated which), "
def r(name, cmp, a, b, na, nb, p, tab, notes):
    return dict(test_family='contingency_2xk', test_reported=T + "%s, %s (2x2)" % (name, cmp), method_reported='unspecified',
                counts=[[a, na - a], [b, nb - b]], exact_stat='chisq', reported_p=p, data_source='table %d, derived' % tab,
                notes=notes + '; columns: factor present / absent (derived)', quote=M + "|" + F, qloc='methods|table footnote')
A = ('ACLF yes vs no', 371, 446, 'rows: ACLF yes (n=371) / no (n=446)')
D = ('90-day mortality yes vs no in ACLF', 112, 259, 'rows: LT-free 90-day death yes (n=112) / no (n=259)')
T1 = ('90-day mortality, nonsurvivors vs survivors, training set', 83, 171, 'rows: nonsurvivors (n=83) / survivors (n=171), training set')
rows2 = [('primary hepatic carcinoma', 23, 7, '< 0.001', 14, 9, '0.002'), ('chronic hepatitis B', 225, 265, '0.774', 74, 151, '0.167'),
         ('chronic hepatitis C', 12, 24, '0.171', 4, 8, '0.759'), ('fatty liver disease', 56, 38, '0.004', 13, 43, '0.269'),
         ('alcoholic liver disease', 77, 75, '0.176', 18, 59, '0.164'), ('autoimmune liver disease', 6, 28, '0.001', 2, 4, '0.997'),
         ('schistosomiasis', 13, 5, '0.029', 3, 10, '0.762'), ('cirrhosis with unknown factor', 12, 25, '0.128', 3, 9, '0.998'),
         ('ascites', 149, 20, '< 0.001', 75, 74, '< 0.001'), ('bacterial infection', 196, 10, '< 0.001', 100, 96, '< 0.001'),
         ('hepatic encephalopathy', 49, 0, '< 0.001', 42, 7, '< 0.001'), ('gastrointestinal haemorrhage', 20, 2, '< 0.001', 12, 8, '0.005')]
NEW = []
for name, a1, b1, p1, a2, b2, p2 in rows2:
    NEW.append(r(name, A[0], a1, b1, A[1], A[2], p1, 2, A[3]))
    NEW.append(r(name, D[0], a2, b2, D[1], D[2], p2, 2, D[3]))
for name, a, b, p in [('male gender', 70, 136, '0.397'), ('alcohol use', 31, 71, '0.586'), ('cirrhosis', 58, 85, '0.003'), ('ascites', 49, 43, '< 0.001'),
                      ('bacterial infection', 28, 32, '0.011'), ('hepatic encephalopathy', 35, 5, '< 0.001'), ('gastrointestinal haemorrhage', 7, 6, '0.128')]:
    NEW.append(r(name, T1[0], a, b, T1[1], T1[2], p, 1, T1[3]))
