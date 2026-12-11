P=dict(status='counts',field='haematology / oncology (lymphoma genetics)',ntc='43',nwc='43',meth='exact',stat='prob',
 note='Tables 3-4: WT (n=130) vs SOCS1 mutant (24), major (12), minor (12), three P columns; chemotherapy collapsed to CHOP-like vs non-CHOP and response to CR/CRu vs nC/SD/PR/PD per footnote; "-" read as 0 and empty levels dropped; text PAP-1 test recorded too; several Table 3 % do not match the counts (B symptoms)',
 q="P values refer to Fisher's exact test (including all characteristics except in chemotherapy: CHOP-like vs. non-CHOP and in treatment response CR/CR, unconfirmed vs. nC/SD/PR/PD).",ql='table footnote')
R=[]
G=['SOCS1 mutant','SOCS1 major','SOCS1 minor']
def add(tb,var,levels,rows,ps,q=None):
    for m in range(3):
        wt=[r[0] for r in rows]; x=[r[m+1] for r in rows]
        keep=[i for i in range(len(levels)) if wt[i]+x[i]>0]
        d=dict(test=f"Fisher's exact test, {var} ({', '.join(levels[i] for i in keep)}), WT vs {G[m]} (2x{len(keep)})",counts=[[wt[i] for i in keep],[x[i] for i in keep]],p=ps[m],
          ds=f'table {tb}, exact',notes=f'rows: WT / {G[m]}; columns: '+', '.join(levels[i] for i in keep)+('; empty level dropped' if len(keep)<len(levels) else ''))
        if q: d['q']=q; d['ql']='table footnote'
        R.append(d)
add(3,'age',['<60','>=60'],[[48,14,8,6],[82,10,4,6]],['0.07','0.06','0.37'])
add(3,'sex',['male','female'],[[80,12,6,6],[50,12,6,6]],['0.37','0.54','0.54'])
add(3,'Ann Arbor stage',['I-II','III-IV'],[[41,7,4,3],[52,10,5,5]],['1.0','1.0','1.0'])
add(3,'lesions',['EN only','N only','EN + N'],[[16,4,2,2],[48,7,4,3],[21,4,2,2]],['0.73','0.91','0.75'])
add(3,'B symptoms',['absent','present'],[[48,7,3,4],[33,8,5,3]],['0.40','0.28','1'])
add(3,'IPI factors',['0-1','>=2'],[[51,10,6,4],[46,7,3,4]],['0.79','0.5','1'])
add(3,'chemotherapy',['CHOP-like','non-CHOP'],[[59,15,7,8],[12+13+10,1+2+1,1+1+0,0+1+1]],['0.11','0.48','0.49'])
add(3,'radiotherapy',['no','yes'],[[66,14,5,9],[22,5,4,1]],['1','0.24','0.44'])
add(3,'treatment response',['CR or CRu','nC/SD/PR/PD'],[[36+9,7+2,6+1,1+1],[2+13+16,0+2+3,0+1+1,0+1+2]],['0.78','0.47','0.65'])
add(3,'relapse',['no','yes'],[[86,18,9,9],[15,2,1,1]],['0.74','1.0','1.0'])
Q4="P values refer to Fisher's exact test."
add(4,'COO signature',['GCB','ABC','unclassified'],[[51,19,12,7],[47,2,0,2],[32,3,0,3]],['0.0006','<0.001','0.23'],Q4)
add(4,'mBL signature',['mBL','non-mBL','intermediate'],[[9,1,1,0],[90,19,9,10],[31,4,2,2]],['1','0.6','1'],Q4)
add(4,'CC signature',['BCR','HR','OxPhos'],[[66,10,5,5],[38,8,4,4],[16,2,0,2]],['0.81','1','0.75'],Q4)
add(4,'PAP signature',['BL-PAP','Mind-L','PAP-1','PAP-2','PAP-3','PAP-4'],[[10,0,0,0],[38,7,4,3],[25,12,7,5],[27,1,0,1],[21,3,0,3],[9,1,1,0]],['0.003','0.006','0.13'],Q4)
for r in R:
    if 'chemotherapy' in r['test'] or 'treatment response' in r['test']: r['ds']='table 3, derived: levels collapsed as in the footnote'
R.append(dict(test="Fisher's exact test, SOCS1 mutant among PAP-1 vs non-PAP-1 cases (2x2)",counts=[[12,25],[12,105]],p='P =0.003',ds='results text, derived: total minus mutant',
  notes='rows: PAP-1 (n=37) / non-PAP-1 (n=117); columns: SOCS1 mutant / WT',q="Specifically, 12 SOCS1 mutant cases displayed the PAP-1 signature [n= 12 ( 32 %) of all 37 PAP- 1 vs. n= 12 ( 10 %) of 117 non-PAP- 1 ; P =0.003].",ql='results text'))
