P = 'PMC5038600'
M = sent(P, r"differences between groups were compared with Chi-square or Fisher.s exact test, and pairwise Kruskal-Wallis H test")
NOTE = ("method corrected 2026-11 from the quote: the pairwise comparisons vs Group H (the letters) were made with a pairwise Kruskal-Wallis H test, "
        "not with the chi-square or Fisher test (those compared the three groups; their p is not printed); the row can be a rank_ties row with 2 levels")
names = {1: 'hypotension perioperatively, Group HD vs Group H', 2: 'hypotension perioperatively, Group HDF vs Group H',
         3: 'bradycardia perioperatively, Group HD vs Group H', 4: 'bradycardia perioperatively, Group HDF vs Group H',
         5: 'shivering within 1 h, Group HD vs Group H', 6: 'shivering within 1 h, Group HDF vs Group H'}
Q = {'random_pmc-96-%d' % j: (M, 'methods', 'unspecified', 'Pairwise Kruskal-Wallis H test (after the chi-square or Fisher test of the 3 groups), %s (2 groups, binary outcome)' % names[j], NOTE) for j in range(1, 7)}
def r(name, c, p, sig):
    return dict(test_family='rank_ties', test_reported='Pairwise Kruskal-Wallis H test (after the chi-square or Fisher test of the 3 groups), PONV within 24 h, %s (2 groups, binary outcome)' % name,
                method_reported='unspecified', counts=c, exact_stat='mwu', reported_p=p, reported_significant=sig, data_source='table III, derived',
                notes='rows: compared group / Group H; per-level counts: [no PONV, PONV] (derived n minus yes); Table III gives only letter a (P<0.05 vs Group H)', quote=M, qloc='methods')
NEW = [r('Group HD vs Group H', [[22, 6], [13, 16]], '<0.05 (letter a)', 'true'), r('Group HDF vs Group H', [[22, 7], [13, 16]], 'n.s. (no letter)', 'false')]
