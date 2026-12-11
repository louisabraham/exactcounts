P(799,'breast surgery (preoperative MRI)','counts',40,40,'all tables are images (read): Table 1 (8), Table 2 (9), Table 3 (10, by surgeon), Table 4 (4 recorded; the margin involvement test repeats Table 2; reoperation after involved margin in total mastectomy is 0/11 vs 0/14, not testable, not recorded), Table 7 after propensity matching (8); Table 5 is a literature review (other studies), not recorded')
q="The Chi-square test was used for categorical comparisons of data."
img=' (table image)'
G="rows: conventional imaging group / combined MRI group"
def T(t,a,b,p,tab,n,ds='exact',extra=''):
    R("Chi-square test, "+t+(f" (2x{len(a)})" if len(a)>2 else ""),[a,b],p,ds=tab+img+', '+ds,notes=G+n+extra,q=q,ql='methods')
n1=" (n=733 / 735); N/A rows excluded"
T("tumour location right/left",[363,370],[341,394],"0.23",'table 1',n1)
T("biopsy method (CNB, stereotactic, excisional, FNAC)",[566,61,82,8],[634,83,5,6],"<0.01",'table 1',n1)
T("lymph node positive/negative",[242,491],[241,494],"0.96",'table 1',n1)
T("stage (0, I, II, III, IV)",[123,221,286,99,4],[117,240,302,73,3],"0.29",'table 1',n1)
T("grade (I, II, III)",[128,421,144],[118,364,218],"<0.01",'table 1',n1)
T("ER positive/negative",[538,179],[576,149],"<0.05",'table 1',n1)
T("PR positive/negative",[533,184],[535,190],"0.81",'table 1',n1)
T("HER-2 positive/negative",[162,535],[160,538],"0.89",'table 1',n1)
n2=" (n=733 / 735)"
T("mastectomy type (total mastectomy, BCS)",[356,377],[387,348],"0.13",'table 2',n2)
T("lymph node surgery (none, SLNB, SLNB+ALND, ALND)",[72,282,177,202],[16,426,159,134],"<0.01",'table 2',n2)
T("breast reconstruction yes/no among total mastectomy",[61,295],[154,233],"<0.01",'table 2',n2,ds='derived (no = total mastectomy n minus yes; 61 = 17.1% of 356, 154 = 39.8% of 387)')
T("pathological multifocal yes/no",[63,670],[105,630],"<0.01",'table 2',n2)
T("pathological nipple invasion yes/no",[47,686],[61,674],"0.19",'table 2',n2)
T("pathology margin involvement yes/no",[66,667],[37,698],"<0.01",'table 2',n2,extra="; repeated in Table 4")
T("margin involvement yes/no, total mastectomy",[11,345],[14,373],"0.84",'table 2',n2)
T("margin involvement yes/no, BCS",[55,322],[23,325],"<0.01",'table 2',n2)
T("margin involvement yes/no, with breast reconstruction",[3,58],[7,147],"<0.99",'table 2',n2)
for s,(na,nb),rows in [("surgeon A",(316,329),[("operation type (total mastectomy, BCS)",[158,158],[181,148],"0.21",'exact'),("breast reconstruction yes/no among total mastectomy",[26,132],[57,124],"<0.01",'derived (no = total mastectomy n minus yes; 26 = 16.5% of 158, 57 = 31.5% of 181)'),("overall margin involvement",[24,292],[16,313],"0.19",'derived (no = n minus yes)'),("margin involvement in BCS",[22,136],[12,136],"0.15",'derived (no = n minus yes)'),("margin involvement in total mastectomy",[2,156],[4,177],"0.69",'derived (no = n minus yes)')]),
  ("surgeon B",(261,216),[("operation type (total mastectomy, BCS)",[107,154],[89,127],"<0.99",'exact'),("breast reconstruction yes/no among total mastectomy",[34,73],[40,49],"0.08",'derived (no = total mastectomy n minus yes; 34 = 31.8% of 107, 40 = 44.9% of 89)'),("overall margin involvement",[24,237],[11,205],"0.11",'derived (no = n minus yes)'),("margin involvement in BCS",[18,136],[5,122],"0.03",'derived (no = n minus yes)'),("margin involvement in total mastectomy",[6,101],[6,83],"0.77",'derived (no = n minus yes)')])]:
    for t,a,b,p,ds in rows:
        T(t+", "+s,a,b,p,'table 3',f" ({s}: n={na} / {nb})",ds=ds)
n4=" (patients with involved margins / reoperations)"
T("reoperation yes/no in margin-involved patients",[44,22],[11,26],"<0.01",'table 4',n4)
T("reoperation yes/no in margin-involved BCS",[44,11],[11,12],"<0.01",'table 4',n4,extra="; MRI 'no' printed 12 (52.1)")
T("type of reoperation (further BCS, completion mastectomy)",[30,14],[9,2],"0.48",'table 4',n4)
T("residual cancer in re-excision specimen yes/no",[22,22],[9,2],"0.09",'table 4',n4)
n7=" after propensity score matching (n=641 / 641; matched data tested as independent groups)"
T("tumour location right/left, matched",[317,324],[294,347],"0.22",'table 7',n7)
T("biopsy method (CNB, stereotactic, excision, FNAC), matched",[514,49,65,5],[586,48,1,0],"<0.01",'table 7',n7)
T("lymph node positive/negative, matched",[228,413],[214,412],"<0.01",'table 7',n7)
T("stage (0, I, II, III, IV), matched",[95,197,257,84,4],[106,196,283,56,0],"0.01",'table 7',n7,extra="; the stage rows sum to 637 and 641, and the printed percentages do not fit the counts")
T("grade (I, II, III), matched",[119,376,119],[90,330,212],"<0.01",'table 7',n7)
T("ER positive/negative, matched",[483,151],[517,118],"0.07",'table 7',n7)
T("PR positive/negative, matched",[476,158],[472,163],"0.92",'table 7',n7)
T("HER-2 positive/negative, matched",[141,487],[146,463],"0.01",'table 7',n7)
