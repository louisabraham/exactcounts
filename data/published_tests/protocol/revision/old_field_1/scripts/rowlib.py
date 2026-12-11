# helper functions used by the row-writing snippets (run with python3 -I; imported by path)
def hw(a,h,b):
    n=a+h+b; q=(2*a+h)/(2*n); return [round(q*q,6),round(2*q*(1-q),6),round((1-q)**2,6)]
def minexp(t):
    rs=[sum(r) for r in t]; cs=[sum(c) for c in zip(*t)]; n=sum(rs)
    return min(r*c/n for r in rs for c in cs)
def stat_rule(t,thr=5):
    return 'prob' if minexp(t)<thr else 'chisq'
