P=dict(status='counts',field='veterinary public health (stray dogs)',ntc='4',nwc='4',
 note='abnormalities rural (n=845) vs urban (n=701) dogs, chi-square in results text; printed X2 = 0.35 with p = 0.85 for gross abnormalities does not fit df = 1',
 q='During the stray dog count, we estimated gross health abnormalities in 4.4% (38/845) and 4.7% (33/701) of the dogs residing in rural and urban areas, respectively (chi square = 0.35, p = 0.85).',ql='results text')
R=[]
for lab,a,b,x,p in [('gross health abnormalities',38,33,'0.35','p = 0.85'),('wounds',7,7,'0.12','p = 0.72'),('skin diseases',11,8,'0.08','p = 0.77'),('emaciation',14,12,'0.007','p = 0.95')]:
    d=dict(test=f'chi square, {lab}, rural vs urban dogs (2x2)',counts=[[a,845-a],[b,701-b]],rstat=f'chi square = {x}',p=p,ds=('results text' if lab.startswith('gross') else 'table 4')+', derived: n minus abnormal',
      notes='rows: rural (n=845) / urban (n=701); columns: abnormality / none')
    if not lab.startswith('gross'): d['q']='Gross health abnormalities such as wound (chi square = 0.12, p = 0.72), skin diseases (chi square = 0.08, p = 0.77) and emaciation (chi square = 0.007, p = 0.95) did not differ significantly between the rural and urban areas.'
    R.append(d)
