P(730,'emergency medicine (alcohol intoxication)','counts',8,8,'Table 2 (6) and Table 3 (2) categorical comparisons, non-IVF vs IVF')
q="Categorical variables and continuous variables without normal distribution were compared using the χ2 test and the Mann–Whitney U test, respectively.|χ 2 or Mann–Whitney U test."
n="rows: non-IVF (n=92) / IVF (n=109); no = n minus yes"
R("Chi-square test, male sex, non-IVF vs IVF",[[60,32],[68,41]],"0.68",ds='table 2, derived (no = n minus yes)',notes=n,q=q,ql='methods|table footnote')
R("Chi-square test, arrival in the middle of the night, non-IVF vs IVF",[[47,45],[70,39]],"0.06",ds='table 2, derived (no = n minus yes)',notes=n,q=q,ql='methods|table footnote')
R("Chi-square test, head CT yes/no, non-IVF vs IVF",[[26,66],[31,78]],"0.98",ds='table 2, derived (no = n minus yes)',notes=n,q=q,ql='methods|table footnote')
R("Chi-square test, sedative drug used yes/no, non-IVF vs IVF",[[1,91],[4,105]],"0.25",ds='table 2, derived (no = n minus yes)',notes=n,q=q,ql='methods|table footnote')
R("Chi-square test, escorted by an adult yes/no, non-IVF vs IVF",[[55,34],[74,33]],"0.28",ds='table 2, derived (denominators 89 and 107 from the printed percentages)',recon='55 (61.8%) gives 89 and 74 (69.2%) gives 107; no = denominator minus yes',notes="rows: non-IVF / IVF; denominators 89 / 107 (missing data)",q=q,ql='methods|table footnote')
R("Chi-square test, daily alcohol consumption (seldom, sometimes, almost every day), non-IVF vs IVF (2x3)",[[27,47,14],[24,53,28]],"0.16",ds='table 2, exact (unknown excluded)',notes="rows: non-IVF / IVF; the 'unknown' row (4, 4) is left out: the printed percentages exclude it, and the 2x3 Pearson p (0.155) fits the printed 0.16, the 2x4 p (0.28) does not",q=q,ql='methods|table footnote')
R("Chi-square test, any event that required extra care, non-IVF vs IVF",[[41,51],[50,59]],"0.85",ds='table 3, derived (no = n minus yes)',notes=n,q=q,ql='methods|table footnote')
R("Chi-square test, any event that required extra care, non-IVF vs IVF, patients who drink almost every day",[[6,8],[13,15]],"0.83",ds='table 3, derived (no = n minus yes)',notes="rows: non-IVF (n=14) / IVF (n=28)",q=q,ql='methods|table footnote')
