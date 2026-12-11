P(801,'tropical medicine (mass drug administration safety)','counts',9,9,'Table 3: 9 chi-square tests of any adverse event by participant characteristics; Table 5 p-values are from logistic regression (not in scope)')
q="Categorical variables were compared using χ2-square tests.|Table 3 provides the chi-square test statistics of the incidence and correlates of AEs following MDA."
n="rows: no adverse event / any adverse event; columns: levels"
for t,a,b,s,p in [("sex (male, female)",[4305,4541],[167,275],"19.97","<0.001"),("age group (5-9, 10-17, 18-64, 65+)",[1913,1413,4752,752],[90,63,250,38],"1.73","0.63"),("used bed net (no, yes)",[1680,7153],[90,351],"0.52","0.47"),
 ("used MDA last round (no, yes)",[4341,4235],[209,221],"0.66","0.42"),("use of traditional medicines (no, yes)",[8703,132],[439,2],"2.51","0.11"),("chronic illness (no, yes)",[8105,716],[382,58],"14.03","<0.001"),
 ("chronic LF manifestation (no, yes)",[8502,344],[413,29],"7.80","0.005"),("number of IA tablets taken (1, 2, 3, 4)",[827,1397,4336,1941],[40,64,238,92],"2.50","0.48"),("ever used IA (yes, no)",[4725,2401],[234,127],"0.339","0.56")]:
    R("Chi-square test, any MDA-associated adverse event by "+t+(f" (2x{len(a)})" if len(a)>2 else ""),[a,b],p,stat="X2="+s,ds='table 3, exact',notes=n,q=q,ql='methods|results text')
