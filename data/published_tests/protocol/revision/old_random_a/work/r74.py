P = 'PMC4844605'
M = sent(P, r"Comparisons between groups were evaluated with chi-square for categorical variables")
F1 = grab(P, r"Values are expressed as number \(n\) and percentage and were compared between groups by Chi-square tests\.")
F3 = grab(P, r"Quantitative values are expressed as number \(n\) and percentage and were compared between groups by Chi-square tests\.")
Q = {'random_pmc-74-%d' % j: (M + "|" + F1, 'methods|table footnote') for j in range(1, 7)}
def r(name, c, p, src, notes, q, ql, rb=''):
    return dict(test_family='contingency_2xk', test_reported="Chi-square test, %s (2x2)" % name, method_reported='asymptotic', counts=c, exact_stat='chisq',
                reported_p=p, data_source=src, reconstruction_note=rb, notes=notes, quote=q, qloc=ql)
N1 = 'rows: IUGR (n=36) / control (n=53); columns: yes / no (derived)'
N3 = 'rows: IUGR mothers (n=34) / control mothers (n=43); columns: yes / no (derived)'
T = "... " + grab(P, r"more likely to be primiparous \(89\.3%[^;]*?without having undergone labor \(67\.9% vs\. 32\.8%, Chi square p = 0\.02\)\.")
NEW = [
 r('labor, IUGR vs control newborns', [[18, 18], [32, 21]], '0.333', 'table 1, derived', N1, M + "|" + F1, 'methods|table footnote'),
 r('delivery by cesarean section, IUGR vs control newborns', [[23, 13], [30, 23]], '0.492', 'table 1, derived', N1, M + "|" + F1, 'methods|table footnote'),
 r('ethnicity Caucasian, IUGR vs control mothers', [[27, 7], [28, 15]], '0.489', 'table 3, derived', N3, M + "|" + F3, 'methods|table footnote'),
 r('parity primiparous, IUGR vs control mothers', [[20, 14], [29, 14]], '0.435', 'table 3, derived', N3, M + "|" + F3, 'methods|table footnote'),
 r('assisted reproduction, IUGR vs control mothers', [[9, 25], [10, 33]], '0.794', 'table 3, derived', N3, M + "|" + F3, 'methods|table footnote'),
 r('previous obstetric history, IUGR vs control mothers', [[11, 22], [10, 31]], '0.396', 'table 3, derived: denominators 33 and 41 from the percentages (33.3%, 24.4%)', N3 + '; 1 and 2 mothers missing', M + "|" + F3, 'methods|table footnote'),
 r('singleton gestation, IUGR vs control mothers', [[9, 25], [10, 33]], '0.745', 'table 3, derived', N3 + '; the counts are the same as the assisted reproduction row, with another p (0.745 vs 0.794)', M + "|" + F3, 'methods|table footnote'),
 r('cesarean section, IUGR vs control mothers', [[21, 13], [20, 23]], '0.183', 'table 3, derived', N3, M + "|" + F3, 'methods|table footnote'),
 r('labor, IUGR vs control mothers', [[18, 16], [31, 12]], '0.083', 'table 3, derived', N3 + '; the control cell prints 31 (27.9%), but 31 of 43 is 72.1%; 31 copied as printed', M + "|" + F3, 'methods|table footnote'),
 r('pre-eclampsia, IUGR vs control mothers', [[8, 26], [1, 42]], '0.009', 'table 3, derived', N3, M + "|" + F3, 'methods|table footnote'),
 r('healthy before pregnancy, IUGR vs control mothers', [[22, 10], [36, 5]], '0.046', 'table 3, derived: denominators 32 and 41 from the percentages (68.8%, 87.8%)', N3, M + "|" + F3, 'methods|table footnote'),
 r('chronic hypertension, IUGR vs control mothers', [[4, 28], [1, 40]], '0.161', 'table 3, derived: denominators 32 and 41 from the percentages (12.5%, 2.4%)', N3, M + "|" + F3, 'methods|table footnote'),
 r('primiparous, ART vs non-ART pregnancies', [[25, 3], [32, 29]], '0.001', 'rebuilt from % in the results text', 'rows: ART (n=28) / non-ART (n=61) newborns (Table 1); columns: yes / no', T, 'results text', '89.3% of 28 = 25; 52.5% of 61 = 32'),
 r('multiple pregnancy, ART vs non-ART pregnancies', [[22, 6], [10, 51]], '< 0.001', 'rebuilt from % in the results text', 'rows: ART (n=28) / non-ART (n=61) newborns (Table 1); columns: yes / no', T, 'results text', '78.6% of 28 = 22; 16.4% of 61 = 10'),
 r('elective cesarean without labor, ART vs non-ART pregnancies', [[19, 9], [20, 41]], '0.02', 'rebuilt from % in the results text', 'rows: ART (n=28) / non-ART (n=61) newborns (Table 1); columns: yes / no; the unit (newborn or mother) is not clear', T, 'results text', '67.9% of 28 = 19; 32.8% of 61 = 20'),
]
