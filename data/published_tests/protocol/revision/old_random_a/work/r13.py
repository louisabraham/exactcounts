P = 'PMC11768605'
C = sent(P, r"For the comparison of proportions, the chi-square test was used")
MW = grab(P, r"categorical variables are presented as counts \(n\) and frequencies\. For the comparison between the two groups, the Mann.Whitney rank test was used\.")
Q = {'random_pmc-13-%d' % j: (C, 'table footnote') for j in range(1, 6)}
Q['random_pmc-13-6'] = (MW, 'table footnote')
