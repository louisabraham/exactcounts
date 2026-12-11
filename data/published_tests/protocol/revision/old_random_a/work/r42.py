P = 'PMC11089209'
q = (sent(P, r"while categorical variables were compared using chi-square test") + "|" + sent(P, r"p > 0.05 on all chi-square tests"), 'methods|results text')
Q = {'random_pmc-42-%d' % j: q for j in range(1, 4)}
