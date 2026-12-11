P = 'PMC8397618'
q = sent(P, r"were compared using Fisher.s test or the .2 test as appropriate")
Q = {'random_pmc-27-%d' % j: (q, 'methods') for j in range(1, 7)}
NN = 'rows: LE-DVT group (n=32) / control (n=576); columns: yes / no (derived)'
def r(name, a, b, p, extra=''):
    return dict(test_family='contingency_2xk', test_reported="Fisher test or chi-square test as appropriate (not stated which), %s, LE-DVT vs control (2x2)" % name,
                method_reported='unspecified', counts=[[a, 32 - a], [b, 576 - b]], exact_stat='chisq', reported_p=p, data_source='table 3, derived', notes=NN + extra, quote=q, qloc='methods')
NEW = [r('smoking status yes', 0, 13, '0.391'), r('surgical history', 23, 345, '0.177'),
       r('recent surgical history (<=6 months)', 11, 50, '0.000', '; Table 3 gives 34.4%, the text gives 31.4%'),
       r('hemostatic drug use history', 17, 180, '0.010'), r('tumor recurrence or metastasis', 13, 98, '0.001'),
       r('time to the end of radiotherapy >= 24 months', 9, 190, '0.568'), r('corticosteroid treatment', 18, 152, '0.000'), r('ALB <= 35 g/L', 18, 143, '0.000')]
