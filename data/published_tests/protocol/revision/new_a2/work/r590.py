P=dict(status='counts',field='colorectal surgery / oncology (registry)',ntc='13',nwc='13',
 note='Table 1, right hemicolectomy vs appendicectomy in NCRAS (709 vs 289) and SEER (909 vs 794); unknown / not stated categories excluded per footnote; treatment delay (t-test) not counted',
 q='A Pearson’s chi-squared test evaluated the differences between the groups and a t -test evaluated the differences between the means.|** Excluded from the Pearson’s chi-squared test analysis.',ql='methods|table footnote')
R=[]
def t(db,lab,lv,a,b,p,unk=False):
    R.append(dict(test=f"Pearson's chi-squared test, {lab} ({', '.join(lv)}), RHC vs appendicectomy, {db} (2x{len(lv)})",counts=[a,b],p=p,ds='table 1, exact'+(' (unknown category excluded per footnote)' if unk else ''),notes=f'rows: RHC / appendicectomy ({db}); columns: '+', '.join(lv)))
t('NCRAS','age group',['<=29','30-54','55-64','65-74','75+'],[8,267,190,170,74],[15,88,68,62,56],'<0.001 *')
t('NCRAS','sex',['male','female'],[355,354],[139,150],'0.605')
t('NCRAS','stage',['localised/in situ','regional','distant'],[532,68,47],[227,9,10],'<0.001 *',True)
t('NCRAS','rurality',['predominantly rural','predominantly urban','urban with significant rural'],[66,580,63],[34,231,24],'0.492')
t('NCRAS','ethnicity',['White','Asian','Black','mixed','other'],[668,12,6,3,2],[265,3,4,1,3],'0.456',True)
t('NCRAS','IMD quintile',['1','2','3','4','5'],[125,160,164,123,137],[64,54,60,62,49],'0.151')
t('SEER','age group',['<=29','30-54','55-64','65-74','75+'],[8,370,248,188,95],[15,291,236,156,96],'0.523')
t('SEER','sex',['male','female'],[479,430],[407,387],'0.839')
t('SEER','stage',['localised/in situ','regional','distant'],[453,81,368],[480,63,240],'<0.001 *',True)
t('SEER','tumour size',['<2 cm','>2 cm'],[286,342],[336,195],'<0.001 *',True)
t('SEER','chemotherapy',['no/unknown','yes'],[726,183],[708,86],'<0.001 *')
t('SEER','race',['White','Black','other'],[794,74,35],[691,67,31],'0.973',True)
t('SEER','income',['>75,000','40,000-50,000','50,000-60,000','60,000-70,000','<40,000'],[420,51,134,174,19],[338,52,109,182,16],'0.520',True)
