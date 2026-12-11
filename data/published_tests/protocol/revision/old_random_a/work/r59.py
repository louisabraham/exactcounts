P = 'PMC9745479'
q = sent(P, r"a Fisher.s exact test was used to analyze the differences in the dichotomous variables")
Q = {'random_pmc-59-%d' % j: (q, 'methods', '', '', 'software JMP 16 is named in the methods') for j in range(1, 5)}
