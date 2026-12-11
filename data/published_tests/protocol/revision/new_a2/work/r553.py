P=dict(status='counts',field='anaesthesiology / liver transplantation',ntc='25',nwc='25',sw='SPSS ver. 15.0; MedCalc ver. 11.0',
 note='tables are images (read from src/img/553_*); early extubation EX (n=66) vs non-EX (n=41); chi-squared named in methods; NS means P > 0.05; vascular thrombosis 0/66 vs 2/41 printed < 0.001 (not plausible for these counts); indication row sums to 63 and 39; remifentanil 55 (82.3) does not fit 66',
 q="Preoperative, intraoperative, and postoperative variables of recipients and donor-related variables were compared between the groups using the chi-squared test or Student's t-test.",ql='methods')
R=[]
def b(lab,a,c,p,tb):
    d=dict(test=f'chi-squared test, {lab}, EX vs non-EX group (2x2)',counts=[[a,66-a],[c,41-c]],p=p,ds=f'table {tb} (image), derived: n minus yes',notes='rows: EX (n=66) / non-EX (n=41); columns: yes / no; values read from the table image')
    if p=='NS': d['sig']='false'
    R.append(d)
def m(lab,lv,a,c,p,tb):
    d=dict(test=f'chi-squared test, {lab} ({", ".join(lv)}), EX vs non-EX group (2x{len(lv)})',counts=[a,c],p=p,ds=f'table {tb} (image), exact',notes='rows: EX / non-EX; columns: '+', '.join(lv)+'; values read from the table image')
    if p=='NS': d['sig']='false'
    R.append(d)
m('sex',['M','F'],[53,13],[28,13],'NS',1)
m('cause of liver disease',['HBV','HCV','alcohol','others'],[52,2,7,5],[24,2,7,8],'NS',1)
m('indication for liver transplantation',['cirrhosis','cancer','combined'],[25,16,22],[21,6,12],'NS',1)
m('Child-Pugh-Turcotte class',['A','B/C'],[55,11],[23,18],'0.001',1)
for lab,a,c,p in [('diabetes mellitus',15,14,'NS'),('hypertension',15,8,'NS'),('heart disease',1,2,'NS'),('lung disease',0,5,'0.007'),('pleural effusion',3,4,'NS'),
 ('hepatic encephalopathy (>= grade II)',9,16,'0.003'),('hepatorenal syndrome',2,6,'NS'),('ascites (>= 1 L)',20,29,'< 0.001'),('hemodialysis',2,5,'NS')]: b(lab,a,c,p,1)
b('continuous renal replacement therapy',1,3,'NS',2)
m('inhaled anesthetic',['desflurane','sevoflurane','isoflurane'],[24,23,15],[11,21,7],'NS',2)
b('use of remifentanil',55,34,'NS',2)
m('muscle relaxant infusion',['atracurium','esmeron','vecuronium'],[61,1,4],[36,4,1],'NS',2)
m('vasopressor infusion',['none','dopamine or dobutamine','epinephrine or norepinephrine'],[45,8,13],[15,4,22],'0.001',2)
for lab,a,c,p in [('death',1,1,'NS'),('reintubation',1,4,'NS'),('reoperation',1,5,'0.030'),('infectious complication',5,9,'0.032'),('graft dysfunction',1,3,'NS'),('vascular thrombosis',0,2,'< 0.001'),('bleeding episode',1,4,'NS')]: b(lab,a,c,p,3)
