P = 'PMC4244953'
q = sent(P, r"Subgroup comparisons of binomial data were assessed by a chi-square or Fisher")
Q = {'random_pmc-31-%d' % j: (q, 'methods') for j in range(1, 7)}
NN = 'rows: OPCAB (n=171) / ONCAB-BH (n=45); columns: yes / no (derived)'
def r(name, a, b, p, tab=1, extra=''):
    return dict(test_family='contingency_2xk', test_reported="Chi-square or Fisher exact test (Fisher for expected counts < 5; not stated which per row), %s, OPCAB vs ONCAB/BH (2x2)" % name,
                method_reported='unspecified', counts=[[a, 171 - a], [b, 45 - b]], exact_stat='chisq', reported_p=p, data_source='table %d, derived' % tab, notes=NN + extra, quote=q, qloc='methods')
NEW = [r('renal dysfunction', 17, 14, '0.001'), r('COPD', 56, 16, '0.761'), r('acute presentation', 3, 18, '0.000'),
       r('LCOS', 25, 14, '0.013', 2), r('use of inotropes', 66, 26, '0.025', 2), r('use IABP', 5, 6, '0.017', 2), r('AMI', 3, 5, '0.025', 2),
       r('arrythmias', 49, 19, '0.115', 2), r('AKI', 8, 7, '0.019', 2), r('haemodialysis support', 2, 1, '0.564', 2),
       r('respiratory complications', 52, 12, '0.714', 2, '; 12 printed as 28%, 12 of 45 is 26.7%'), r('CNS dysfunction', 12, 5, '0.482', 2),
       r('stroke', 0, 1, '0.339', 2), r('reoperation', 1, 4, '0.012', 2), r('30-day mortality', 5, 3, '0.224', 2)]
