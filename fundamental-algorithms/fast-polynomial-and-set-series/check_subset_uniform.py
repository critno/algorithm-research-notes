from itertools import combinations, product
from math import comb
from fractions import Fraction
import random

def choose(n,m):return comb(n,m) if 0<=m<=n else 0

def hypergeom(N,ones,b,threshold):
    den=choose(N,b)
    assert den
    return Fraction(sum(choose(ones,i)*choose(N-ones,b-i) for i in range(b+1) if i>threshold),den)

def tail(n,p,k):
    if k<=0:return Fraction(1)
    if k>n:return Fraction(0)
    return sum((choose(n,i)*p**i*(1-p)**(n-i) for i in range(k,n+1)),Fraction())

def generate(d,b,wmax,W,s,threshold):
    domain=[v for v in range(1<<d) if v.bit_count()<=wmax]
    p={v:hypergeom(d,v.bit_count(),b,threshold) for v in domain}
    counts={v:0 for v in domain}
    expected=sum(tail(W,p[v],s) for v in domain)
    assert expected<1,(d,b,expected)
    init=expected
    projections=[]
    for j in range(W):
        selected=0;a=0
        for pos in range(d):
            Rmask=((1<<d)-1)^((1<<(pos+1))-1);R=d-pos-1
            candidates=[]
            for include in (False,True):
                aa=a+include
                if not 0<=b-aa<=R:continue
                mm=selected|((1<<pos) if include else 0)
                val=Fraction()
                for v in domain:
                    pcur=hypergeom(R,(v&Rmask).bit_count(),b-aa,threshold-(v&mm).bit_count())
                    val+=(1-pcur)*tail(W-j-1,p[v],s-counts[v])+pcur*tail(W-j-1,p[v],s-counts[v]-1)
                candidates.append((val,mm,aa))
            expected1,selected,a=min(candidates)
            assert expected1<=expected
            expected=expected1
        assert a==b
        projections.append(selected)
        for v in domain:counts[v]+=(v&selected).bit_count()>threshold
    assert expected==0 and max(counts.values())<s
    return domain,projections,init,max(counts.values())

def zeta(v,d,p):
    v=v[:]
    for i in range(d):
        for a in range(1<<d):
            if a>>i&1:v[a]=(v[a]+v[a^(1<<i)])%p
    return v

def evalpoly(a,x,p):
    v=0
    for c in reversed(a):v=(v*x+c)%p
    return v

def mulpoly(a,b,p):
    c=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):c[i+j]=(c[i+j]+x*y)%p
    return c

def repair(d,domain,projs,s,threshold,p,root):
    rng=random.Random(14291);N=1<<d;W=len(projs)
    nodes=[pow(root,j,p) for j in range(W)];assert len(set(nodes))==W
    x=[[rng.randrange(p) if v in domain else 0 for v in range(N)] for j in range(W)]
    av=[[0]*s for _ in range(N)]
    for v in domain:
        js=[j for j,mm in enumerate(projs) if (v&mm).bit_count()>threshold]
        for j in js:
            a=[1];den=1
            for ell in js:
                if ell!=j:
                    a=mulpoly(a,[-nodes[ell],1],p)
                    den=den*(nodes[j]-nodes[ell])%p
            scale=x[j][v]*pow(den,-1,p)%p
            for i,c in enumerate(a):av[v][i]=(av[v][i]+c*scale)%p
    qa=[zeta([av[v][i] for v in range(N)],d,p) for i in range(s)]
    for j,mm in enumerate(projs):
        vals=[(x[j][v]-evalpoly(av[v],nodes[j],p))%p if (v&mm).bit_count()<=threshold else 0 for v in range(N)]
        projected=zeta(vals,d,p)
        out=[(projected[v]+evalpoly([qa[i][v] for i in range(s)],nodes[j],p))%p for v in range(N)]
        assert out==zeta(x[j],d,p)

for d,b,wmax,W,s,threshold in ((6,3,2,12,7,1),(8,4,2,12,7,1),(7,3,2,10,6,1)):
    domain,projs,init,mx=generate(d,b,wmax,W,s,threshold)
    print(f'd={d}, b={b}, W={W}, allowed={len(domain)}, exact initial potential={init}, max deletions={mx} < {s}')
    repair(d,domain,projs,s,threshold,101,2)
    repair(d,domain,projs,s,threshold,257,3)
print('All deterministic conditional-expectation family and batched repair identity tests passed.')
