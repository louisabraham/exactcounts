P(811,'radiology (radiomics, nasopharyngeal carcinoma)','counts',10,10,'Table 1: 5 categorical tests in the training set and 5 in the validation set, ORN vs metastasis; test per row not stated (chi-square or Fisher); Hosmer-Lemeshow not in scope')
q="Mann–Whitney U test and Pearson chi-square test (or Fisher test) were used for continuous and categorical variables, respectively."
for s,(a,b) in [("training set",(25,21)),("validation set",(14,11))]:
    nn=f"rows: ORN (n={a}) / metastasis (n={b}), {s}"
    d={"training set":dict(g=([19,6],[15,6],"0.725"),st=([2,10,8,3,2],[1,7,6,4,3],"0.886"),cc=(22,20,"0.373"),ln=(2,7,"0.033"),bn=(2,1,"0.654")),
       "validation set":dict(g=([11,3],[8,3],"0.739"),st=([1,4,6,2,1],[1,2,4,2,2],"0.901"),cc=(13,10,"0.476"),ln=(0,4,"0.006"),bn=(1,0,"0.275"))}[s]
    R("Pearson chi-square or Fisher test (not stated per row), gender male/female, ORN vs metastasis, "+s,[d['g'][0],d['g'][1]],d['g'][2],method='unspecified',es='',notes=nn+("; ORN female printed 6 (24.4%)" if s=='training set' else ""),q=q,ql='methods')
    R("Pearson chi-square or Fisher test (not stated per row), overall stage (I, II, III, IVA, IVB), ORN vs metastasis, "+s+" (2x5)",[d['st'][0],d['st'][1]],d['st'][2],method='unspecified',es='',notes=nn,q=q,ql='methods')
    for t,k in [("concurrent chemotherapy",'cc'),("cervical lymphadenopathy",'ln'),("radiation-induced brain necrosis",'bn')]:
        x,y,p=d[k]
        R("Pearson chi-square or Fisher test (not stated per row), "+t+" yes/no, ORN vs metastasis, "+s,[[x,a-x],[y,b-y]],p,method='unspecified',es='',ds='table 1, derived (no = group n minus yes)',notes=nn,q=q,ql='methods')
