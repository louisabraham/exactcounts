P(790,'oncology (hepatocellular carcinoma, bioinformatics)','counts',9,9,'Table 1: 6 tests in TCGA and 3 in ICGC, high vs low GMScore; the unknown categories are part of the tested tables (the vascular invasion p fits only with them)')
q="The Student’s t-test, chi-square test, Fisher’s exact probability test, or Mann-Whitney U test were used to compare the differences between groups."
nt="rows: high GMScore (n=142) / low GMScore (n=223), TCGA"; ni="rows: high GMScore (n=119) / low GMScore (n=112), ICGC"
def T(t,a,b,p,n,extra=''):
    R("Chi-square or Fisher exact test (not stated per row), "+t+(f" (2x{len(a)})" if len(a)>2 else ""),[a,b],p,method='unspecified',es='',notes=n+extra,q=q,ql='methods')
T("age (<=65, >65), high vs low GMScore, TCGA",[91,51],[136,87],"0.552",nt)
T("gender (female, male), high vs low GMScore, TCGA",[51,91],[68,155],"0.281",nt)
T("stage (I+II, III+IV, unknown), high vs low GMScore, TCGA",[87,49,6],[167,38,18],"<0.001",nt,"; unknown column kept")
T("histology grade (G1+G2, G3+G4, unknown), high vs low GMScore, TCGA",[72,68,2],[158,62,3],"<0.001",nt,"; unknown column kept")
T("alpha-fetoprotein (<=200, >200 ng/ml, unknown), high vs low GMScore, TCGA",[58,38,46],[143,37,43],"<0.001",nt,"; unknown column kept")
T("vascular invasion (no, yes, unknown), high vs low GMScore, TCGA",[64,47,31],[141,59,23],"0.001",nt,"; unknown column kept: the Pearson p with it is 0.0008, without it 0.022")
T("age (<=65, >65), high vs low GMScore, ICGC",[46,73],[43,69],"0.967",ni)
T("gender (female, male), high vs low GMScore, ICGC",[33,86],[28,84],"0.638",ni)
T("stage (I+II, III+IV), high vs low GMScore, ICGC",[63,56],[78,34],"0.009",ni,"; unknown 0 / 0 dropped")
