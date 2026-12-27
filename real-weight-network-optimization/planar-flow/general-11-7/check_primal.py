"""Small exact primal recovery. The exponential reference solver enumerates bases.
The test algorithm uses complete terminal distances and an explicit residual graph.
No use of the asymptotic data structures is claimed.
"""
from collections import Counter
from itertools import combinations, product
from fractions import Fraction
from random import Random

rng=Random(277112)
C=Counter()
V=range(4)
E=range(6)
N=16
# Planar K4. The first three edges bound the outer triangle counterclockwise.
edges=[(i,(i+1)%3) for i in range(3)]+[(i,3) for i in range(3)]
faces=[(i,3) for i in range(3)]+[((i-1)%3,i) for i in range(3)]

def div(x):
    b=[0]*4
    for (u,v),f in zip(edges,x):
        b[u]+=f
        b[v]-=f
    return b

def cost(x,c):
    return sum(a*b for a,b in zip(x,c))

def brute(b,l,h,c):
    ans=None
    for base in combinations(E,3):
        other=sorted(set(E)-set(base))
        for mask in product([l,h],repeat=3):
            x=[0]*6
            for e,side in zip(other,mask): x[e]=side[e]
            rem=[u-v for u,v in zip(b,div(x))]
            free=set(base)
            while free:
                deg=Counter(i for e in free for i in edges[e])
                leaf=next((i for i in V if deg[i]==1),None)
                if leaf is None: break
                e=next(e for e in free if leaf in edges[e])
                u,v=edges[e]
                x[e]=rem[u] if u==leaf else -rem[v]
                rem[u]-=x[e]
                rem[v]+=x[e]
                free.remove(e)
            if not free and all(l[e]<=x[e]<=h[e] for e in E):
                assert div(x)==b
                y=cost(x,c)
                if ans is None or y<ans: ans=y
    assert ans is not None
    return ans

def walk(arcs,s,t):
    # Best simple path with a fixed secondary order on arc tuples.
    def dfs(u,seen):
        if u==t:
            yield 0,()
            return
        for (i,j,tag),d in arcs.items():
            if i!=u or j in seen: continue
            for q,p in dfs(j,seen|{j}):
                yield d+q,((i,j,tag),)+p
    return min(dfs(s,{s}))

def solve(z,a,Q,d):
    f={(i,j):0 for i in Q for j in Q if i!=j}
    for place in reversed(range(max(abs(t) for t in z).bit_length())):
        f={e:2*v for e,v in f.items()}
        r=[(1 if i>=0 else -1)*(abs(i)>>place) for i in z]
        r[a]-=sum(r)
        for (i,j),v in f.items():
            r[i]-=v
            r[j]+=v
        while any(r):
            s=next(i for i in Q if r[i]>0)
            t=next(i for i in Q if r[i]<0)
            arcs={(i,j,1):d[i,j][0] for i,j in f}
            arcs.update({(j,i,-1):-d[i,j][0] for i,j in f if f[i,j]})
            _,path=walk(arcs,s,t)
            for i,j,tag in path:
                if tag==1: f[i,j]+=1
                else:
                    f[j,i]-=1
                    C["reverse steps"]+=1
            r[s]-=1
            r[t]+=1
            C["augmentations"]+=1
    return f

def trial(j):
    x0=[rng.randrange(-22,20) for _ in E]
    l=[x-rng.randrange(6) for x in x0]
    h=[x+rng.randrange(6) for x in x0]
    c=[rng.randrange(-7,8)*N**rng.choice([0,0,10,23]) for _ in E]
    if j%6==0: c=[0,0,0,0,0,0]
    # Integer numerators. Use different rational units for costs and flow.
    b=[0]*4
    w={}
    for e,(i,k) in enumerate(faces):
        b[i]-=c[e]
        b[k]+=c[e]
        w[i,k,1]=h[e]-x0[e]
        w[k,i,1]=x0[e]-l[e]
    part=list(V)
    steps=0
    while any(b):
        A=max(map(abs,b))
        a=next(i for i in V if abs(b[i])==A)
        z=[(1 if t>=0 else -1)*(abs(t)*N**8//A) for t in b]
        z[a]-=sum(z)
        Q=[i for i in V if z[i]]
        d={(i,k):walk(w,i,k) for i in Q for k in Q if i!=k}
        f=solve(z,a,Q,d)
        for e,v in f.items():
            if v<=N: continue
            for i,k,_ in d[e][1]:
                g,r=part[i],part[k]
                if g==r: continue
                part=[g if u==r else u for u in part]
                b[g]+=b[r]
                b[r]=0
                w[k,i,1]=-w[i,k,1]
                C["merges"]+=1
        assert max(map(abs,b))*N**4<=A
        steps+=1
        assert steps<=3
    C["rounds"]+=steps
    p=[walk(w,0,i)[0] for i in V]
    x=[x0[e]+p[k]-p[i] for e,(i,k) in enumerate(faces)]
    assert div(x)==div(x0)
    assert all(l[e]<=x[e]<=h[e] for e in E)
    opt=brute(div(x0),l,h,c)
    assert cost([Fraction(t,13) for t in x],[Fraction(t,19) for t in c])==Fraction(opt,13*19)
    C["primal optima"]+=1

if __name__=='__main__':
    if not __debug__: raise RuntimeError("enable assertions")
    for case in range(160): trial(case)
    print('PASS',dict(C))

