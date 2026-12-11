P=dict(status='counts',field='colorectal surgery',ntc='11',nwc='11',meth='unspecified',stat='auto',sw='SPSS 21',
 note='Tables 1 and 3: Turnbull-Cutait (n=22) vs coloanal anastomosis (n=11); Table 4: uneventful (n=26) vs morbidity (n=7); "Pearson chi-squared or Fisher exact" without a rule per row; exact_stat prob when an expected count < 5',
 q="Pearson's chi‐squared test or Fisher's exact test was used for the comparison of categorical data.",ql='methods')
R=[]
def two(lab,a,na,b,nb,p,tb,g):
    R.append(dict(test=f"Pearson chi-squared or Fisher exact test, {lab}, {g} (2x2)",counts=[[a,na-a],[b,nb-b]],p=p,ds=f'table {tb}, derived: n minus yes',notes=f'rows: {g.replace(" vs "," / ")}; columns: yes / no; test per row not stated'))
G1='Turnbull-Cutait vs CAA'; G2='uneventful vs any morbidity'
two('male gender',11,22,6,11,'0.805',1,G1)
R.append(dict(test=f'Pearson chi-squared or Fisher exact test, pT status (pT 0-2, pT 3-4), {G1} (2x2)',counts=[[10,12],[5,6]],p='1.000',ds='table 1, exact',notes='rows: Turnbull-Cutait / CAA; columns: pT 0-2 / pT 3-4'))
two('pN positive',8,22,8,11,'0.049',1,G1)
two('neoadjuvant treatment',19,22,11,11,'0.534',1,G1)
two('any complication',4,22,3,11,'0.661',3,G1)
two('anastomosis-related complication',2,22,2,11,'0.586',3,G1)
R.append(dict(test=f'Pearson chi-squared or Fisher exact test, Clavien-Dindo grade (1-3, 3b), {G1} (2x2)',counts=[[20,2],[9,2]],p='0.586',ds='table 3, exact',notes='rows: Turnbull-Cutait / CAA; columns: grade 1-3 / grade 3b; as printed (grade 1-3 also counts patients without complication)'))
two('male gender',12,26,5,7,'0.235',4,G2)
R.append(dict(test=f'Pearson chi-squared or Fisher exact test, pT group (pT 0-2, pT 3-4), {G2} (2x2)',counts=[[11,15],[4,3]],p='0.674',ds='table 4, exact',notes='rows: uneventful (n=26) / morbidity (n=7); columns: pT 0-2 / pT 3-4'))
two('neoadjuvant treatment',24,26,6,7,'0.523',4,G2)
two('pN-positive disease',12,26,4,7,'0.688',4,G2)
