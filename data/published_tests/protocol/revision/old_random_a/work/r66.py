P = 'PMC6676444'
q = (sent(P, r"The correlation of miR-545 with clinicopathological characteristics of NSCLC was calculated through the Chi-squared test") + "|" + grab(P, r"Statistical analyses were performed by the .2 test\."), 'methods|table footnote')
Q = {'random_pmc-66-%d' % j: q for j in range(1, 6)}
