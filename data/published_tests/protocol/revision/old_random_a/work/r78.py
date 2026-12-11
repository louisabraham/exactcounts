P = 'PMC12357500'
q = (sent(P, r"Mann-Whitney U test and Wilcoxon signed rank test were used for pair wise comparisons") + "|Test used: Mann Whitney", 'methods|table footnote')
Q = {'random_pmc-78-%d' % j: q for j in range(1, 7)}
