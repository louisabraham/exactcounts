P = 'PMC12512793'
q = sent(P, r"The Fisher exact test was used to test the differences in categorical variables")
Q = {'random_pmc-40-%d' % j: (q, 'methods') for j in range(1, 7)}
def r(tab, g, name, c, p, src, extra=''):
    k = len(c[0])
    return dict(test_family='contingency_2xk', test_reported="Fisher exact test, %s, %s (2x%d)" % (name, g[0], k), method_reported='exact', counts=c,
                exact_stat='prob', reported_p=p, data_source='table %d, %s' % (tab, src), notes='rows: %s; ' % g[1] + extra, quote=q, qloc='methods')
G2 = ('cases vs controls', 'SARS-CoV-2 cases (n=119) / controls (n=116)', 119, 116)
G3 = ('asymptomatic vs symptomatic cases', 'asymptomatic (n=88) / symptomatic (n=31)', 88, 31)
def yn(tab, g, name, a, b, p):
    return r(tab, g, name, [[a, g[2] - a], [b, g[3] - b]], p, 'derived: n minus yes', 'columns: yes / no')
def lv(tab, g, name, c, p, cols, src='exact'):
    return r(tab, g, name, c, p, src, 'columns: ' + cols)
NEW = []
for tab, g, d in [(2, G2, dict(major=(32, 31, '1.00'), minor=([[30, 21, 22, 9, 27, 10], [29, 14, 29, 12, 27, 5]], '0.50'),
                                tier=([[46, 59, 14], [39, 69, 8]], '0.24'), rcog=([[34, 12, 73], [30, 10, 76]], '0.81'),
                                fhr=(116, 111, '0.50'), inc=(64, 64, '0.90'), brady=(4, 2, '0.69'), tachy=(4, 6, '0.54'),
                                var=([[36, 8, 75], [35, 7, 74]], '1.00'), cyc=(44, 43, '1.00'), acc=(49, 46, '0.90'), nodec=(35, 34, '1.00'),
                                late=(66, 70, '0.51'), atyp=(70, 60, '0.30'), prol=(25, 27, '0.75'), brady2=(4, 3, '1.00'), sin=(2, 1, '1.00'),
                                uc=([[39, 7, 73], [39, 10, 67]], '0.67'), ap=([[35, 28, 56], [36, 23, 57]], '0.80'))),
                   (3, G3, dict(major=(21, 11, '0.24'), minor=([[22, 17, 17, 6, 20, 6], [8, 4, 5, 3, 7, 4]], '0.85'),
                                tier=([[36, 43, 9], [10, 16, 5]], '0.53'), rcog=([[27, 9, 52], [7, 3, 21]], '0.67'),
                                fhr=(87, 29, '0.17'), inc=(44, 20, '0.21'), brady=(1, 3, '0.05'), tachy=(2, 2, '0.28'),
                                var=([[27, 5, 56], [9, 3, 19]], '0.71'), cyc=(31, 13, '0.52'), acc=(37, 12, '0.93'), nodec=(28, 7, '0.37'),
                                late=(48, 18, '0.84'), atyp=(50, 20, '0.53'), prol=(17, 8, '0.45'), brady2=(2, 2, '0.28'), sin=(2, 0, '1.00'),
                                uc=([[28, 4, 56], [11, 3, 17]], '0.47')))]:
    NEW += [yn(tab, g, 'CTG major abnormalities', *d['major']),
            lv(tab, g, 'number of minor CTG abnormalities (1-6)', d['minor'][0], d['minor'][1], '1, 2, 3, 4, 5, 6'),
            lv(tab, g, 'three-tier classification (category I, II, III)', d['tier'][0], d['tier'][1], 'category I, II, III'),
            lv(tab, g, 'RCOG classification (normal, non-reassuring, abnormal)', d['rcog'][0], d['rcog'][1], 'normal, non-reassuring, abnormal'),
            yn(tab, g, 'baseline FHR 110-160 bpm', *d['fhr']), yn(tab, g, 'increase FHR > 10%', *d['inc']),
            yn(tab, g, 'acute fetal bradycardia (baseline FHR)', *d['brady']), yn(tab, g, 'gross tachycardia', *d['tachy']),
            lv(tab, g, 'baseline variability (decreased, increased, other)', d['var'][0], d['var'][1],
               'decreased, increased, other (derived: n minus the two printed levels; the level layout of the test is not printed)', 'derived: other = n minus printed levels'),
            yn(tab, g, 'loss of cycling', *d['cyc']), yn(tab, g, 'absence of accelerations', *d['acc']),
            yn(tab, g, 'decelerations not present', *d['nodec']), yn(tab, g, 'late decelerations', *d['late']),
            yn(tab, g, 'atypical decelerations', *d['atyp']), yn(tab, g, 'prolonged decelerations', *d['prol']),
            yn(tab, g, 'acute fetal bradycardia (decelerations)', *d['brady2']), yn(tab, g, 'sinusoidal pattern', *d['sin']),
            lv(tab, g, 'uterine contractions (excessive, >50% non interpretable, other)', d['uc'][0], d['uc'][1],
               'excessive, >50% non interpretable, other (derived: n minus the two printed levels; the level layout of the test is not printed)', 'derived: other = n minus printed levels')]
    if 'ap' in d:
        NEW.append(lv(tab, g, 'abnormal patterns 1 h before birth (rare, few, frequent)', d['ap'][0], d['ap'][1], 'rare (< 10 min), few (10-30 min), frequent (> 30 min)'))
