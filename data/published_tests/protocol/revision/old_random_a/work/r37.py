P = 'PMC9060045'
q = sent(P, r"the chi.square test or Fisher.s exact probability method were used for comparisons between groups")
Q = {'random_pmc-37-%d' % j: (q, 'methods') for j in range(1, 7)}
T = "Chi-square test or Fisher exact test (not stated which), "
A = ('eGFR>=60 normoalbuminuria (n=5500)', 'eGFR<60 normoalbuminuria (n=674)', 5500, 674)
B = ('eGFR<60 albuminuria (n=386)', 'eGFR<60 normoalbuminuria (n=674)', 386, 674)
def r(name, c, p, src, notes):
    return dict(test_family='contingency_2xk', test_reported=T + name, method_reported='unspecified', counts=c, exact_stat='chisq', reported_p=p,
                data_source=src, notes=notes, quote=q, qloc='methods')
def yn(name, g, a, b, p, extra=''):
    return r("%s, %s vs %s (2x2)" % (name, g[0], g[1]), [[a, g[2] - a], [b, g[3] - b]], p, 'table 2, derived: n minus yes',
             'rows: %s / %s; columns: yes / no' % (g[0], g[1]) + extra)
def lv(name, g, c, p, lev):
    return r("%s (%s), %s vs %s (2x%d)" % (name, lev, g[0], g[1], len(c[0])), c, p, 'table 2, exact', 'rows: %s / %s; columns: %s' % (g[0], g[1], lev))
NEW = [
 r("family history of DM across 4 groups (2x4)", [[1557, 419, 142, 90], [3943, 1152, 532, 296]], '<.001', 'table 1, derived: n minus yes',
   'rows: yes / no; columns: 4 groups (n = 5500, 1571, 674, 386)'),
 lv('sex', A, [[1928, 3572], [538, 136]], '≤.001', 'male / female'),
 lv('smoking status', A, [[4549, 147, 739], [539, 27, 100]], '.074', 'no / occasional / regular'),
 lv('drinking status', A, [[4159, 857, 414], [467, 141, 55]], '≤.001', 'no / occasional / regular'),
 yn('RAAS blockade', A, 287, 51, '.011'),
 yn('NDDM', A, 2883, 299, '≤.001', '; Table 2 prints 2883 (52.4%) for the eGFR>=60 group, Table 1 prints 2855 (51.9%)'),
 yn('MI', A, 44, 15, '≤.001'), yn('stroke', A, 104, 28, '≤.001'), yn('LEAD', A, 17, 6, '.032'), yn('DR', A, 87, 17, '.079'),
 lv('sex', B, [[255, 131], [538, 136]], '≤.001', 'male / female'),
 lv('smoking status', B, [[310, 15, 57], [539, 27, 100]], '.994', 'no / occasional / regular'),
 lv('drinking status', B, [[296, 58, 27], [467, 141, 55]], '.033', 'no / occasional / regular'),
 yn('RAAS blockade', B, 59, 51, '≤.001'), yn('NDDM', B, 122, 299, '≤.001'),
 yn('MI', B, 14, 15, '.240'), yn('stroke', B, 12, 28, '.408'), yn('LEAD', B, 4, 6, '.906'), yn('DR', B, 13, 17, '.446'),
]
