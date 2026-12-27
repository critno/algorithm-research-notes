"""Exhaustive matching checks of the parity formula and its fractional refinement.
Uses only Python standard library. With no arguments runs the recorded fixed seed.
"""
from itertools import combinations
import random
from collections import Counter
from functools import lru_cache

@lru_cache(None)
def mats(v):
    if not v: return ((),)
    return tuple(((v[0],w),)+p for w in v[1:] for p in mats(tuple(x for x in v if x not in (v[0],w))))

def components(vertices,edges):
    d={x:frozenset([x]) for x in vertices}
    for (a,b) in edges:
        s=d[a]|d[b]
        for x in s: d[x]=s
    return set(d.values())

def kruskal(n,a):
    # Independent threshold connectivity and a second, sequential union computation.
    v=tuple(range(n))
    old={frozenset([i]) for i in v}
    born={}
    gap={}
    r={}
    for t in sorted(set(a.values())):
        cc=components(v,[e for e,y in a.items() if y<=t])
        for s in cc-old: born[s]=t
        for s in old-cc:
            if len(s)>1: gap[s]=t-born[s]
        for e,w in a.items():
            if e not in r and any(set(e)<=s for s in cc): r[e]=w-t
        old=cc
    assert len(old)==1
    cc={i:{i} for i in v}
    A=tree=0
    for e in sorted(a,key=lambda e:(a[e],-e[0],-e[1])):
        x,y=(cc[j] for j in e)
        if x==y: continue
        tree+=a[e]
        if len(x)%2 and len(y)%2: A+=a[e]
        s=x|y
        for u in s: cc[u]=s
    root_term=0 if n%2 else born[frozenset(v)]
    assert 2*A==tree+root_term-sum(g for s,g in gap.items() if len(s)%2==0)
    return gap,r,A,tree

def fractional2(n,r):
    # Twice the optimum from independent enumeration of the directed cycle covers.
    b=n+n%2
    w=dict(r)
    if n%2:
        for x in range(n): w[x,n]=0
    @lru_cache(None)
    def dp(i,rest):
        if not rest: return 0
        return min([10**12]+[w[min(i,j),max(i,j)]+dp(i+1,tuple(x for x in rest if x!=j))
                             for j in rest if (min(i,j),max(i,j)) in w])
    return dp(0,tuple(range(b)))

def audit(n,c,rng,ct):
    v=tuple(range(n))
    roots=v if n%2 else [None]
    ms={x:[p for p in mats(tuple(i for i in v if i!=x)) if all(e in c for e in p)] for x in roots}
    def cost(p): return sum(c[e] for e in p)
    U={x:min(map(cost,ms[x])) for x in roots}
    p={i:(U[i]+rng.randint(0,7) if n%2 else rng.randint(-8,8)) for i in v}
    a={(i,j):c[i,j]+p[i]+p[j] for i,j in c}
    gap,r,A,tree=kruskal(n,a)
    F2=fractional2(n,r)
    P=sum(p.values())
    if n%2:
        assert 2*P-tree<=sum(p[i]-U[i] for i in v)
        assert P-A<=sum(p[i]-U[i] for i in v)
        _,_,A0,t0=kruskal(n,{(i,j):c[i,j]+U[i]+U[j] for i,j in c})
        assert A0==sum(U.values()) and t0==2*A0
    ct['tests']+=1
    ct['fractional_gain']+=F2>0
    for x in roots:
        E=sum(g for s,g in gap.items() if len(s)%2==0 and x in s)
        ct['positive_E']+=E>0
        base=A-P+p.get(x,0)+E
        assert 2*base+F2<=2*U[x]
        for mat in ms[x]:
            ct['matchings']+=1
            rv=sum(r[e] for e in mat)
            assert 2*rv>=F2
            total=2*(base+rv)
            for s,g in gap.items():
                t=sum((i in s)!=(j in s) for i,j in mat)-(len(s)-(x in s))%2
                assert t>=0 and t%2==0
                total+=g*t
                if cost(mat)==U[x] and 2*g>2*(U[x]-base)-F2: assert t==0
            assert total==2*cost(mat)

def signed():
    for distinct in [0,1]:
        c={(0,1):0,(0,2):0,(1,2):0,(0,3):0,(distinct,4):0,(3,4):2}
        lamb=[0,0,0,1,1]
        z=frozenset([0,1,2])
        r={e:int((e[0] in z)!=(e[1] in z)) for e in c}
        for v in range(5): r[v,5]=int(v in z)
        F2=-fractional2(6,{e:-w for e,w in r.items()})
        assert F2==(6 if distinct else 4)
        for v in range(5):
            vals=[]
            for m in mats(tuple(i for i in range(5) if i!=v)):
                if any(e not in c for e in m): continue
                val=sum(c[e] for e in m)
                vals.append(val)
                up=1-lamb[v]+int(v in z)
                assert val==up+1-sum(r[e] for e in m)-r[v,5]
            assert up-min(vals)<=F2//2-1
    print('Signed examples passed.')

if __name__=='__main__':
    rng=random.Random(20261227)
    ct=Counter()
    for n in range(3,10):
        for _ in range(100):
            c={e:rng.randint(-8,8) for e in combinations(range(n),2)
               if e[1]==e[0]+1 or e==(0,n-1) or rng.random()<.52}
            audit(n,c,rng,ct)
    print('Parity identities passed.',dict(ct))
    signed()
