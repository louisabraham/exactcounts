P(782,'cardiology (CTEPH registry)','no_counts',17,0,'tables are images (read); only whole percentages printed: Table 1 by treatment group PEA / BPA / no PEA-BPA (11 tests), Table 2 VKA vs NOAC (4 tests), text: death by group, perioperative mortality by centre volume; sizes rows')
q="Subgroups were compared using the Mann-Whitney or Kruskal-Wallis test for continuous variables and the χ2 test for categorical variables."
nt="only whole percentages printed (table image); "
Z("Chi-square tests, binary variables (male, history of VTE, hospitalization for RHF, oxygen at diagnosis, oxygen after treatment start, PH drugs before intervention, PH drugs at 1 year, PH drugs at any time) by group PEA (605) / BPA (185) / no PEA-BPA (219)",3,2,1009,ntss=8,q=q,ql='methods',notes=nt+"Table 1")
Z("Chi-square test, NYHA class (I-II, III, IV) by treatment group (3 groups)",3,3,1009,fam='contingency_rxc',q=q,ql='methods',notes=nt+"Table 1")
Z("Chi-square test, anticoagulation (VKA, NOAC, other) by treatment group (3 groups)",3,3,1009,fam='contingency_rxc',q=q,ql='methods',notes=nt+"Table 1; the third category (other, 100 minus VKA minus NOAC) is an assumption")
Z("Chi-square test, PH drugs on procedural discharge, PEA vs BPA",2,2,790,q=q,ql='methods',notes=nt+"Table 1; not applicable for the no PEA/BPA group")
Z("Chi-square test, death during follow-up (7%, 11%, 27%) by treatment group (3 groups), P < 0.001",3,2,1009,q=q,ql='methods',notes=nt+"results text")
Z("Chi-square tests, male sex and history of VTE, VKA (549) vs NOAC (243)",2,2,792,ntss=2,q=q,ql='methods',notes=nt+"Table 2")
Z("Chi-square tests, NYHA class (3 levels) and intervention (PEA, BPA, neither), VKA vs NOAC",3,2,792,ntss=2,q=q,ql='methods',notes=nt+"Table 2")
Z("Chi-square test (test not stated for this comparison), perioperative mortality at large centres (2.5%, n=405) vs small or medium centres (4.5%, n=200), P = 0.178",2,2,605,q=q,ql='methods',notes=nt+"results text; counts can be about 10 / 9 deaths, not printed")
