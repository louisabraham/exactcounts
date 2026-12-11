P = 'PMC12347592'
M = sent(P, r"Sample characteristics were compared among the delivery methods via the Pearson.s chi-square test")
C = grab(P, r"\+ Pearson.s chi-square test;")
F = grab(P, r"\+\+ Fisher.s exact test;")
Q = {'random_pmc-69-1': (M + "|" + F, 'methods|table footnote')}
for j in range(2, 6): Q['random_pmc-69-%d' % j] = (M + "|" + C, 'methods|table footnote')
