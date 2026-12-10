import numpy as np, exactcounts
from fractions import Fraction
from moments import moments
from moment_bound import best_bound
rng=np.random.default_rng(3); bad=0
for trial in range(10):
    r,c=rng.integers(2,4),rng.integers(3,5)
    P=rng.dirichlet(np.ones(r*c)*0.8).reshape(r,c)
    tab=rng.multinomial(rng.integers(30,80),P.ravel()).reshape(r,c)
    if (tab.sum(0)==0).any() or (tab.sum(1)==0).any(): continue
    tab=tab.tolist(); ex=exactcounts.table_test(tab,stat='chisq').pvalue
    n=[sum(x) for x in tab]; cs=[sum(x) for x in zip(*tab)]; N=sum(n)
    t=sum(Fraction((N*tab[i][j]-n[i]*cs[j])**2,N*n[i]*cs[j]) for i in range(r) for j in range(c))
    b=float(best_bound(moments(tab,6),t,6)[0]); ok=b>=ex*(1-1e-9); bad+=not ok
    print(r,c,N,'exact %.3e bound %.3e'%(ex,b),ok)
print('violations',bad)
