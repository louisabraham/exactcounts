P = 'PMC8623236'
q = (grab(P, r"The univariant relationship between participants. data and their awareness level was tested using the Pearson chi-square test\.") + "|P: Pearson X2 test", 'methods|table footnote')
Q = {'random_pmc-61-%d' % j: q for j in range(1, 5)}
