P=dict(status='counts',field='oncology / pathology (breast cancer)',ntc='36',nwc='36',sw='R version 4.1.2',
 note='Table 1: low vs high CD39, CD73 in tumour cells, CD73 in TIL (9 variables each); Table 2: low vs high CD73 in TIL within HR+, HER2+, TN subgroups; unknown categories kept as printed (not clear if the paper included them); empty columns dropped',
 q='For intergroup comparisons, Student’s t -test or the Wilcoxon rank sum test was used for continuous variables, and the χ 2 test was using for descriptive data.',ql='methods')
R=[]
def add(tb,var,levels,rows,ps,markers,ns):
    for m,(mk,p) in enumerate(zip(markers,ps)):
        lo=[r[2*m] for r in rows]; hi=[r[2*m+1] for r in rows]
        keep=[i for i in range(len(levels)) if lo[i]+hi[i]>0]
        c=[[lo[i] for i in keep],[hi[i] for i in keep]]
        R.append(dict(test=f'χ2 test, {var} ({", ".join(levels[i] for i in keep)}), low vs high {mk} (2x{len(keep)})',counts=c,p=p,ds=f'table {tb}, exact',
          notes=f'rows: low (n={ns[m][0]}) / high (n={ns[m][1]}) {mk}; columns: '+', '.join(levels[i] for i in keep)+('; empty level dropped' if len(keep)<len(levels) else '')))
M1=['CD39','CD73 in tumour cells','CD73 in TIL']; N1=[(185,287),(447,25),(341,131)]
add(1,'menopause',['pre','post','unknown'],[[70,124,179,15,136,58],[110,163,265,8,201,72],[5,0,3,2,4,1]],['0.013','< 0.001','0.653'],M1,N1)
add(1,'T stage',['1','2','3','4'],[[81,179,248,12,181,79],[91,95,174,12,140,46],[11,8,18,1,15,4],[2,5,7,0,5,2]],['0.001','0.771','0.537'],M1,N1)
add(1,'N stage',['N0','node +'],[[108,195,288,15,218,85],[77,92,159,10,123,46]],['0.034','0.653','0.931'],M1,N1)
add(1,'ER',['negative','positive'],[[64,58,102,20,71,51],[121,229,345,5,270,80]],['0.001','< 0.001','< 0.001'],M1,N1)
add(1,'PR',['negative','positive'],[[76,83,139,20,98,61],[109,204,308,5,243,70]],['0.009','< 0.001','< 0.001'],M1,N1)
add(1,'HER2',['negative','positive','unknown'],[[122,235,341,16,272,85],[56,43,91,8,55,44],[7,9,15,1,14,2]],['< 0.001','0.362','< 0.001'],M1,N1)
add(1,'TIL',['1','2','3'],[[95,189,267,17,259,25],[62,67,125,4,69,60],[28,31,55,4,13,46]],['0.007','0.413','< 0.001'],M1,N1)
add(1,'Ki-67',['<10%','>=10%','unknown'],[[32,78,107,3,86,24],[100,171,253,18,185,86],[53,38,87,4,70,21]],['< 0.001','0.276','0.079'],M1,N1)
add(1,'histologic grade',['1','2','3','unknown'],[[29,57,85,1,67,19],[62,139,194,7,155,46],[76,75,136,15,99,52],[18,16,32,2,20,14]],['0.001','0.013','0.017'],M1,N1)
M2=['CD73 in TIL, HR+ subgroup','CD73 in TIL, HER2+ subgroup','CD73 in TIL, TN subgroup']; N2=[(273,82),(55,44),(41,30)]
add(2,'T stage',['1','2','3','4'],[[156,53,22,27,14,14],[102,28,26,16,26,12],[11,1,5,1,1,2],[4,0,2,0,0,2]],['0.327','0.093','0.115'],M2,N2)
add(2,'N stage',['N0','node +'],[[182,55,27,35,24,16],[91,27,28,9,17,14]],['0.999','0.004','0.846'],M2,N2)
add(2,'histologic grade',['1','2','3','unknown'],[[65,17,5,3,0,0],[139,36,19,15,6,3],[54,20,26,17,32,26],[15,9,5,9,3,1]],['0.228','0.422','0.625'],M2,N2)
