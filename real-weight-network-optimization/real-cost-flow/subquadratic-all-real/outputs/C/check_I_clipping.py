"""Verify the two-sided price update in 10-I-audit.md on bounded networks."""
from fractions import Fraction as F
from collections import Counter
from random import Random
from itertools import product

r=Random(95217)
count=Counter()

def balances(n,e,x):
    b=[0]*n
    for (u,v),a in zip(e,x):
        b[u]+=a
        b[v]-=a
    return b

def solve(n,e,c,lo,hi,flows):
    values=[sum(a*b for a,b in zip(c,x)) for x in flows]
    best=min(values)
    good=[x for x,v in zip(flows,values) if v==best]
    x=good[0]
    d=[0]*n
    for _ in range(n):
        old=d[:]
        for (i,j),g,l,u,f in zip(e,c,lo,hi,x):
            if f<u: d[j]=min(d[j],d[i]+g)
            if f>l: d[i]=min(d[i],d[j]-g)
        if old==d:
            break
    assert old==d
    return good,[-v for v in d]

def verify(e,x,p,c,lo,hi):
    for (i,j),v,w,l,h in zip(e,x,c,lo,hi):
        red=w-p[i]+p[j]
        assert not v<h or red>=0
        assert not v>l or red<=0

def graph():
    n=r.randint(2,6)
    e=[(i,(i+1)%n) for i in range(n)]
    e.extend((r.randrange(n),r.randrange(n)) for _ in range(r.randint(0,3)))
    m=len(e)
    den=r.choice([2,3,5,7,11])
    low=[r.randint(-3,1) for _ in e]
    cap=[r.randint(0,2) for _ in e]
    opts=[[F(a+j,den) for j in range(k+1)] for a,k in zip(low,cap)]
    lo=[o[0] for o in opts]; hi=[o[-1] for o in opts]
    x=tuple(r.choice(o) for o in opts)
    b=balances(n,e,x)
    flows=[y for y in product(*opts) if balances(n,e,y)==b]
    # Integer-scaled network vertices lie on this rational grid.
    c=[r.randint(-7,7)*2**r.choice([0,1,3,6,13,60])+r.randint(-3,3) for _ in e]
    p=[0]*n; a=[0]*m
    for j in reversed(range(max(abs(t).bit_length() for t in c))):
        bit=[((abs(t)>>j)&1)*(1 if t>=0 else -1) for t in c]
        h=[2*(old-p[u]+p[v])+d for (u,v),old,d in zip(e,a,bit)]
        g=[max(-n-1,min(n+1,q)) for q in h]
        a=[2*t+d for t,d in zip(a,bit)]
        good,q=solve(n,e,g,lo,hi,flows)
        newp=[2*z+t for z,t in zip(p,q)]
        for y in good:
            for k in range(m):
                assert h[k]==g[k] or y[k]==x[k]
            verify(e,y,newp,a,lo,hi)
        count["prefixes"]+=1
        count["optima"]+=len(good)
        count["upper_clip"]+=sum(1 for z in h if z<-n-1)
        count["lower_clip"]+=sum(1 for z in h if z>n+1)
        x=r.choice(good); p=newp
    assert a==c
    verify(e,x,p,c,lo,hi)
    count["graphs"]+=1

if __name__=="__main__":
    for _ in range(240):
        graph()
    print(dict(sorted(count.items())))
