Q="Continuous variables were checked using one-way analysis of variance (ANOVA) and classified variables using the Chi-square test."
QH=" | post hoc Tests p, Bonferroni-adjusted"
QUOTES={"random_pmc-318-1":(Q+" | There were no significant differences in age (df = 2,117, F = 2.742, p = 0.069), gender (χ2 = 1.364, p = 0.506)","methods|results text")}
for j in (2,3,4): QUOTES[f"random_pmc-318-{j}"]=(Q+QH,"methods|table header")
