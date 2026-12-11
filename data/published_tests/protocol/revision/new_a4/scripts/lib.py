# helper for spec files
PAPERS=[]; ROWS=[]
_cur={}
import json as _j
META=_j.load(open('/private/tmp/claude-502/-Users-louis-code-fast-multinomial/f33bcc18-8af3-41af-8611-853149f8a83b/scratchpad/a4/meta.json'))
def P(rank,field,status,n_tests,n_with,note,cit=None):
    m=META[str(rank)]
    _cur.clear(); _cur.update(dict(rank=rank,pmcid=m['pmcid'],doi=m['doi'],citation=cit or m['citation'],journal=m['journal'],year=m['year'],field=field,status=status,n_tests_on_counts=str(n_tests),n_with_counts=str(n_with),note=note,j=0))
    PAPERS.append(_cur.copy())
def R(test,counts,p,fam='contingency_2xk',stat='',method='asymptotic',es='chisq',sw='not stated',ds='table 1, exact',notes='',q='',ql='',sig='',recon='',alt='two-sided',null='',err='',errnote=''):
    _cur['j']+=1
    ROWS.append(dict(id=f"random_pmc-{_cur['rank']}-{_cur['j']}",audit='random_pmc',field=_cur['field'],doi=_cur['doi'],citation=_cur['citation'],journal=_cur['journal'],year=_cur['year'],
      test_family=fam,test_reported=test,software_reported=sw,method_reported=method,in_paper='true',counts=str(counts),null_probs=str(null) if null else '',power_params='',test_params='',
      exact_stat=es,alternative=alt,alpha='0.05',reported_statistic=stat,reported_p=p,reported_significant=sig,data_source=ds,reconstruction_note=recon,reporting_error_manual=err,reporting_error_note=errnote,
      notes=notes,counts_public='true',k_paper='',r_paper='',n_paper='',n_tests_same_size='',why_not_exact='',data_availability='',method_quote=q,method_quote_location=ql,_rank=_cur['rank']))
def Z(test,k,r,n,method='asymptotic',fam='contingency_2xk',ntss=1,avail='not stated',notes='',q='',ql='',sw=''):
    _cur['j']+=1
    ROWS.append(dict(id=f"random_pmc-{_cur['rank']}-{_cur['j']}",audit='random_pmc',field=_cur['field'],doi=_cur['doi'],citation=_cur['citation'],journal=_cur['journal'],year=_cur['year'],
      test_family=fam,test_reported=test,software_reported=sw,method_reported=method,in_paper='true',counts='',null_probs='',power_params='',test_params='',exact_stat='',alternative='',alpha='',reported_statistic='',reported_p='',reported_significant='',data_source='',reconstruction_note='',reporting_error_manual='',reporting_error_note='',
      notes=notes,counts_public='false',k_paper=str(k),r_paper=str(r),n_paper=str(n),n_tests_same_size=str(ntss),why_not_exact='',data_availability=avail,method_quote=q,method_quote_location=ql,_rank=_cur['rank']))
def rebuild(n,pct,dec=1):
    """resistant count k with round(100k/n, dec) == pct; returns k or None when not unique"""
    ks=[k for k in range(n+1) if abs(round(100*k/n+1e-9,dec)-pct)<1e-9 or abs(100*k/n-pct)<=0.5*10**-dec+1e-9]
    return ks[0] if len(ks)==1 else None
def chi2(t):
    from scipy.stats import chi2_contingency
    t=[list(r) for r in t]
    # drop empty columns
    cols=[j for j in range(len(t[0])) if sum(r[j] for r in t)>0]
    t=[[r[j] for j in cols] for r in t]
    s,p,_,_=chi2_contingency(t,correction=False); return s,p
