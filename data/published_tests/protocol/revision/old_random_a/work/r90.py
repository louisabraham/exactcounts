P = 'PMC1855931'
q = (grab(P, r"P values for categorical variables are based on chi squared tests, and on t-tests for continuous variables\."), 'table footnote')
Q = {'random_pmc-90-%d' % j: q for j in range(1, 7)}
