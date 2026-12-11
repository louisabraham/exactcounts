M = "Categorical data were expressed as n (%) and analyzed by the chi-squared test (n ≥ 5) or Fisher's exact test (n < 5)."
QC = (M + "|Chi-squared test.", "methods|table footnote")
QF = (M + "|Fisher's exact test.", "methods|table footnote")
Q = {
 'random_pmc-1-1': QF, 'random_pmc-1-2': QF, 'random_pmc-1-3': QF,
 'random_pmc-1-4': QC, 'random_pmc-1-5': QF, 'random_pmc-1-6': QC,
}
def r(t, m, c, p, st, src="table 1, derived: n minus yes", q=None):
    q = q or (QF if m == 'exact' else QC)
    return dict(test_family='contingency_2xk', test_reported=t, method_reported=m, counts=c, exact_stat=st,
                reported_p=p, data_source=src, notes="rows: training / testing; columns: yes / no", quote=q[0], qloc=q[1])
NEW = [
 r("Fisher exact test, co-medication training vs testing (2x2)", 'exact', [[17, 206], [3, 53]], '0.774', 'prob'),
 r("Chi-squared test, AML training vs testing (2x2)", 'asymptotic', [[30, 193], [8, 48]], '0.871', 'chisq'),
 r("Chi-squared test, hypoproteinemia training vs testing (2x2)", 'asymptotic', [[143, 80], [34, 22]], '0.636', 'chisq'),
 r("Chi-squared test, sepsis training vs testing (2x2)", 'asymptotic', [[80, 143], [14, 42]], '0.110', 'chisq'),
]
