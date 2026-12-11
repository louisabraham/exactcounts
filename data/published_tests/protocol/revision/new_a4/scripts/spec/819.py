P(819,'geriatrics (intrinsic capacity, biomarkers)','counts',6,6,'Table 2: 6 categorical comparisons across intrinsic capacity groups (high 367, medium 257, low 215); age groups have no own p (the p is for mean age); test per row not stated (chi-square or Fisher); Hosmer-Lemeshow not in scope')
q="Comparisons of baseline characteristics across different IC groups were performed by analysis of variance (ANOVA) for continuous variables and chi-square tests or Fisher's exact test for categorical variables."
cg="columns: high IC (n=367), medium IC (n=257), low IC (n=215)"
def T(t,c,p,fam='contingency_2xk',ds='table 2, exact',extra=''):
    R("Chi-square or Fisher exact test (not stated per row), "+t+" by intrinsic capacity group",c,p,fam=fam,method='unspecified',es='',ds=ds,notes=extra,q=q,ql='methods')
T("sex female/male (2x3)",[[140,120,120],[227,137,95]],"<0.01",ds='table 2, derived (male = group n minus female)',extra="rows: female / male; "+cg)
T("education (4 levels) (3x4)",[[24,161,114,68],[41,114,66,36],[68,92,45,10]],"<0.01",fam='contingency_rxc',extra="rows: high, medium, low IC; columns: no schooling, elementary, junior/senior high, college")
T("smoking status (no, sometimes, frequently) (3x3)",[[300,7,60],[201,5,51],[183,5,27]],"0.33",fam='contingency_rxc',extra="rows: high, medium, low IC; columns: no, sometimes, frequently")
T("hearing loss yes/no (2x3)",[[1,5,17],[366,252,198]],"<0.01",ds='table 2, derived (no = group n minus yes)',extra="rows: yes / no; "+cg)
T("APOE e4 carrier yes/no (2x3)",[[49,37,38],[317,216,177]],"0.37",ds='table 2, derived (denominators 366, 253, 215 from the printed percentages; n = 835 printed)',extra="rows: carrier / non-carrier; columns: high, medium, low IC; denominators from the percentages sum to 834")
T("5-HTTLPR genotype (S/S, S/L, S/XL, L/L or L/XL) (3x4)",[[167,128,21,48],[116,94,17,24],[93,86,13,19]],"0.63",fam='contingency_rxc',extra="rows: high, medium, low IC; n = 826")
