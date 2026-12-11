P = 'PMC9793504'
M = sent(P, r"Bivariate associations with cluster membership were evaluated with chi-squared tests")
L = grab(P, r"Bivariate relationships are evaluated with chi-squared tests \(ANOVA for the age\)\.")
Q = {'random_pmc-58-%d' % j: (M + "|" + L, 'methods|table footnote') for j in range(1, 7)}
