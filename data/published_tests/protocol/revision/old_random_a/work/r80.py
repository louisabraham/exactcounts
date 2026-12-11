P = 'PMC10987606'
M = grab(P, r"The baseline characteristics and surgical procedures were compared between the two groups using the .2 test or Fisher.s exact test for categorical variables[^.]*\.")
W = sent(P, r"After propensity score matching, we compared the surgical outcomes between the two groups using the Wilcoxon")
Q = {'random_pmc-80-%d' % j: (M, 'methods') for j in range(1, 7)}
T = "Chi-square test or Fisher exact test (not stated which), "
G1 = 'rows: drainage retinotomy (n=559) / no drainage retinotomy (n=1328)'
G2 = 'rows: drainage retinotomy (n=544) / no drainage retinotomy (n=544), propensity-matched cohort (matched pairs, tested as independent groups)'
def r(name, c, p, tab, src, notes):
    return dict(test_family='contingency_2xk', test_reported=T + name + ' (2x%d)' % len(c[0]), method_reported='unspecified', counts=c, exact_stat='chisq',
                reported_p=p, data_source='table %d, %s' % (tab, src), notes=notes, quote=M, qloc='methods')
def yn1(name, a, b, p): return r(name, [[a, 559 - a], [b, 1328 - b]], p, 1, 'derived', G1 + '; columns: yes / no')
def yn2(name, a, b, p, n=544, extra=''): return r(name + ', matched cohort', [[a, n - a], [b, n - b]], p, 2, 'derived', G2 + '; columns: yes / no' + extra)
def lv2(name, c, p, cols, extra=''): return r(name + ', matched cohort', c, p, 2, 'exact', G2 + '; columns: ' + cols + extra)
def mw(name, c, p, cols):
    return dict(test_family='rank_ties', test_reported="Wilcoxon-Mann-Whitney test, %s, matched cohort" % name, method_reported='unspecified', counts=c, exact_stat='mwu',
                reported_p=p, data_source='table 2, derived', notes=G2 + '; binary outcome tested by Wilcoxon-Mann-Whitney (methods); per-level counts: ' + cols, quote=W, qloc='methods')
NEW = [
 yn1('combination of scleral buckling', 41, 102, '0.84'), yn1('combination of cataract surgery', 161, 430, '0.13'), yn1('ILM peeling', 147, 291, '0.042'),
 r('tamponade (air, SF6, C3F8, SO)', [[26, 457, 13, 61], [243, 928, 32, 69]], '< 0.001', 1, 'exact (n = 557 and 1272)', G1 + '; columns: air, SF6, C3F8, SO'),
 yn2('sex male', 375, 372, '0.90'), yn2('eye right', 298, 283, '0.39'),
 lv2('lens status (aphakia, phakia, pseudophakia)', [[2, 362, 74], [3, 369, 66]], '0.70', 'aphakia, phakia, pseudophakia', '; rows sum to 438 (missing data)'),
 lv2('macular status (on, off)', [[233, 311], [234, 310]], '1.0', 'on, off'),
 yn2('choroidal detachment', 34, 23, '0.17'),
 lv2('maximum retinal break location (5 sites)', [[263, 139, 94, 46, 2], [253, 145, 105, 38, 3]], '0.71', 'upper temporal, upper nasal, lower temporal, lower nasal, posterior pole'),
 lv2('number of retinal breaks (1, 2, 3, >=4)', [[258, 130, 62, 94], [275, 119, 64, 86]], '0.70', '1, 2, 3, >=4'),
 lv2('PVR grade (N, B, C)', [[463, 37, 44], [460, 44, 40]], '0.67', 'N, B, C'),
 yn2('combination of scleral buckling', 35, 41, '0.55'), yn2('combination of cataract surgery', 155, 149, '0.74'),
 yn2('ILM peeling', 101, 101, '1.0', 417, '; denominator 417 from the printed 24.2% (not stated)'),
 lv2('tamponade (air, SF6, C3F8, SO)', [[26, 454, 13, 51], [22, 449, 18, 55]], '0.72', 'air, SF6, C3F8, SO'),
 mw('primary anatomical success', [[34, 510], [24, 520]], '0.22', '[failure, success]'),
 mw('secondary surgery for ERM', [[536, 8], [537, 7]], '1.0', '[no, yes]'),
]
