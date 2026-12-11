P = 'PMC7698744'
M = grab(P, r"Differences in proportions as counts were tested by use of exact Chi-square tests\.")
Q = {'random_pmc-97-1': (M + "|" + grab(P, r"a significantly higher proportion than Eley cartridges, of which all fitted \(Chi-sq = 10\.26, df = 1, p = 0\.002\)"), 'methods|results text'),
     'random_pmc-97-2': (M + "|" + grab(P, r"a significant difference in count \(Chi-sq = 29\.41, df = 1, p < 0\.001\)"), 'methods|results text'),
     'random_pmc-97-3': (M + "|" + grab(P, r"a significant difference between brands \(Chi-sq = 44\.44, df = 1, p < 0\.001\)"), 'methods|results text')}
