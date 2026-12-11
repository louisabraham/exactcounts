P=dict(status='counts',field='psychiatric genetics (alcoholism)',ntc='12',nwc='8',meth='unspecified',stat='auto',sw='SPSS 11.0',
 note='Table 1 is an image (read from src/img/605_*); alcoholics (162) vs controls (172), genotype (2x3) and allele (2x2) tests for 4 GABA-A genes; "chi-square or Fisher where appropriate"; beta2 TT 0/0 dropped; 4 Hardy-Weinberg tests (p in text) not recorded: the sample is not stated and the printed p do not fit the control or case genotype counts; Table 2 compares means (ANOVA)',
 q="For the case-control genetic comparisons, differences in genotype and allele frequencies between groups were evaluated by using the chi-square test or Fisher's exact test, where appropriate.",ql='methods')
R=[]
for g,lv,a,c,p,al,ac,pa in [('GABA-A alpha1',['AA','AG','GG'],[28,70,64],[42,92,38],'0.002',[126,198],[176,168],'0.001'),
 ('GABA-A alpha6',['CC','CT','TT'],[54,72,36],[82,74,16],'0.001',[180,144],[238,106],'0.000'),
 ('GABA-A beta2',['CC','CT'],[144,18],[160,12],'0.250',[306,18],[332,12],'0.197'),
 ('GABA-A gamma2',['AA','AC','CC'],[36,76,50],[46,80,46],'0.551',[148,176],[172,172],'0.264')]:
    alle=lv[0][0]+', '+lv[-1][-1] if g!='GABA-A beta2' else 'C, T'
    R.append(dict(test=f'chi-square or Fisher exact test, {g} genotype ({", ".join(lv)}), alcoholics vs controls (2x{len(lv)})',counts=[a,c],p=p,ds='table 1 (image), exact',
      notes='rows: alcoholics (n=162) / controls (n=172); columns: '+', '.join(lv)+('; TT (0/0) dropped' if g=='GABA-A beta2' else '')+'; values read from the table image'))
    R.append(dict(test=f'chi-square or Fisher exact test, {g} allele ({alle}), alcoholics vs controls (2x2)',counts=[al,ac],p=pa,ds='table 1 (image), exact',
      notes=f'rows: alcoholics (324 alleles) / controls (344 alleles); columns: alleles {alle}; values read from the table image'))
