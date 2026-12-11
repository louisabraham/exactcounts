P = 'PMC9666512'
q = (sent(P, r"Quantitative differences were tested by the Chi-squared test for goodness of fit or by Fisher.s exact test") + "|" +
     grab(P, r"quantitative differences were tested by the Chi-squared test for goodness of fit or by Fisher.s exact test\."), 'methods|table footnote')
Q = {'random_pmc-99-%d' % j: q for j in range(1, 6)}
