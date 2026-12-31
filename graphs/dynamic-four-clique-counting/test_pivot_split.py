"""Exact separate internal pivot threshold verification."""
from test_k4 import pair_scan,clone,edge_set,edit
from itertools import product,combinations
from fractions import Fraction as F
import random

def base(g,H,J):
    assert H<=J
    Q={(u,v):0 for u in H for v in H};R={(u,v):dict.fromkeys(H,0) for u,v in Q}
    for w in range(len(g)):
        if w not in J:
            for u,v,y in product(g[w]&H,repeat=3):R[u,v][y]+=1
    for u,v in Q:
        Z=g[u]&g[v]&J
        hi={y:len(g[y]&Z) for y in J}
        for y in H:R[u,v][y]+=hi[y]
        Q[u,v]=sum(hi[z] for z in Z)//2
    for a,b in edge_set(g):
        if a in J and b in J:continue
        if a in J:a,b=b,a
        for u,v in product(g[a]&H,repeat=2):Q[u,v]+=int(u in g[b] and v in g[b])
    return {uv:(Q[uv],R[uv]) for uv in Q}

def row(g,H,J,U):
    assert H<=J
    Q=dict.fromkeys(H,0);R={v:dict.fromkeys(H,0) for v in H}
    for w in U-J:
        for v,y in product(g[w]&H,repeat=2):R[v][y]+=1
    for v in H:
        Z=U&g[v]&J;hi={y:len(g[y]&Z) for y in J}
        for y in H:R[v][y]+=hi[y]
        Q[v]=sum(hi[z] for z in Z)//2
    for a,b in edge_set(g):
        if a not in U or b not in U or (a in J and b in J):continue
        if a in J:a,b=b,a
        for v in g[a]&H:Q[v]+=int(v in g[b])
    return {v:(Q[v],R[v]) for v in H}

if __name__=='__main__':
    rng=random.Random(77777);tests=basepairs=rowpairs=strict=0
    for rep in range(500):
        n=rng.randrange(3,13);g=[set() for _ in range(n)]
        p=rng.random()
        for a,b in combinations(range(n),2):
            if rng.random()<p:edit(g,a,b,1)
        for T in range(1,n,2):
            for S in (0,T//2,T):
                H={v for v in range(n) if len(g[v])>T}
                J={v for v in range(n) if len(g[v])>S}
                if H<J:strict+=1
                for (u,v),ans in base(g,H,J).items():
                    assert ans==pair_scan(g,H,g[u],g[v]);basepairs+=1
                for i in range(3):
                    U={v for v in range(n) if rng.random()<.5}
                    for v,ans in row(g,H,J,U).items():
                        assert ans==pair_scan(g,H,U,g[v]);rowpairs+=1
                tests+=1
    print('separate pivot tests',tests,'strict H subset J',strict,'base pair Q/R',basepairs,'arbitrary row pair Q/R',rowpairs)
    a,b,l,k,x=map(F,['.4696','.409','.4697','.879','.940'])
    r0,r1,w=map(F,['1.428427','.910804','2.371339'])
    f=r0*(1-b)+r1*(2-2*a)
    terms={'2a':2*a,'2l':2*l,'a+l':a+l,'k':k,'low_setup':1+2*b-k,'high_setup':f-k,'low_refresh':1+b-l,'high_refresh':w*(1-b)-l,'pair_refresh':1+k-2*l}
    for name,v in terms.items():
        print(name,str(v),float(v));assert v<x
    assert max(terms.values())<x and F(3,2) <= (2-2*a)/(1-b) <=2 and b<a
    print('shape',float((2-2*a)/(1-b)))
    print('limit_setup',float(F('5.678462')/F('6.0534445')),'limit_refresh',float(4*w/(3*(w+1))))
    print('ALL EXACT PIVOT CHECKS PASSED')
