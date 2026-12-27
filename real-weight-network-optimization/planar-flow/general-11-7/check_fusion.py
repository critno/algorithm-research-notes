"""Finite exact checks for the new order and grouping lemmas."""
from random import Random
from collections import Counter
from heapq import heappop, heappush
from itertools import combinations
rng = Random(261227)
counts = Counter()

def grid(n):
    # Independent nonnegative costs shifted by a vertex potential.
    pot = [rng.randrange(-13,14) for _ in range(n*n)]
    adj = [[] for _ in pot]
    for a in range(n*n):
        i,j = divmod(a,n)
        for u,v in [(i-1,j),(i,j+1),(i+1,j),(i,j-1)]:
            if 0<=u<n and 0<=v<n:
                adj[a].append((u*n+v,rng.randrange(6)))
    B = [*range(n),*range(2*n-1,n*n,n),*range(n*n-2,n*n-n-1,-1),
         *range(n*n-2*n,0,-n)]
    D,orders=[],[]
    for a in range(n*n):
        par=[None]*(n*n)
        dist=[10**8]*(n*n)
        dist[a]=0
        heap=[(0,a)]
        while heap:
            w,u=heappop(heap)
            if w!=dist[u]: continue
            for v,c in adj[u]:
                if w+c<dist[v]:
                    dist[v]=w+c
                    par[v]=u
                    heappush(heap,(w+c,v))
        order=[]
        def dfs(u):
            order.append(u)
            ns=[v for v,c in adj[u]]
            k=0 if u==a else ns.index(par[u])+1
            for v in ns[k:]+ns[:k]:
                if par[v]==u: dfs(v)
        dfs(a)
        assert len(set(order))==n*n
        orders.append(order)
        D.append([d+pot[v]-pot[a] for v,d in enumerate(dist)])
    return D,orders,B

def test_orders(D,orders,B):
    V=list(range(len(D)))
    for rep in range(65):
        a,b,c=rng.sample(V,3)
        for outer in (False,True):
            if outer:
                a,b,c=rng.sample(B,3)
                cycle=B[B.index(a)+1:]+B[:B.index(a)]
                if cycle.index(c)<cycle.index(b): b,c=c,b
                order=sorted(V,key=lambda q:tuple(D[r][q]-D[a][q] for r in cycle))
            else: order=orders[a]
            wb,wc=(D[a][q]-D[x][q] for x,q in zip((b,c),rng.choices(V,k=2)))
            w={a:0,b:wb,c:wc}
            marks=[]
            sets=[set(),set()]
            for j,q in enumerate(order):
                key=lambda x:(D[x][q]+w[x],x)
                r=[key(x)<key(a) for x in (b,c)]
                for i in range(2):
                    if r[i]: sets[i].add(j)
                if r[0]!=r[1]: marks.append(0 if r[0] else 1)
            changes=sum(x!=y for x,y in zip(marks,marks[1:]))
            if outer:
                assert marks==sorted(marks)
                l=rng.randrange(len(order))
                u=rng.randrange(l,len(order))
                A,C=[{x for x in s if l<=x<=u} for s in sets]
                assert (A==C)==((len(A),sum(A))==(len(C),sum(C)))
                counts["anchor orders"]+=1
            else:
                assert changes<=2
                counts["DFS orders"]+=1
                counts["two turns"]+=changes==2

def test_split(tab,groups,cols,w,h):
    # At exceptional groups substitute a direct local answer.
    def ranked(q,sites):
        return sorted(sites,key=lambda j:(tab[q][j]+w[j],j))
    def walk(q,g,sites):
        if len(sites)<=2*h: return sites
        L,R=sites[:len(sites)//2],sites[len(sites)//2:]
        def key(i,U):
            z=ranked(i,U)[h-1]
            return tab[i][z]+w[z],z
        left=[key(G[0],L)<key(G[0],R) for G in groups]
        assert left==sorted(left, reverse=True)
        u=sum(left)-1
        if g<u:
            counts["far left"]+=1
            return ranked(groups[u][0],R)[:h]+walk(q,g,L)
        if g>u+1:
            counts["far right"]+=1
            return ranked(groups[u+1][0],L)[:h]+walk(q,g,R)
        counts["exception"]+=1
        return ranked(q,sites)[:h]
    for g,G in enumerate(groups):
        for q in G:
            out=walk(q,g,cols)
            assert ranked(q,out)[:h]==ranked(q,cols)[:h]
            counts["prefix sets"]+=1

def test_groups(tab,m):
    t,s=len(tab),len(tab[0])
    order=list(range(t))
    ranks=[]
    for j in range(s-1):
        order.sort(key=lambda i:tab[i][j]-tab[i][j+1])
        ranks.append({x:r for r,x in enumerate(order)})
    seen=set()
    def rec(rows,l,r):
        if not rows: return
        def group(off):
            ret={}
            bad=[]
            for i in rows:
                p={(rr[i]+off)//m for rr in ranks[l:r-1]} or {i//m}
                if len(p)==1: ret.setdefault(p.pop(),[]).append(i)
                else: bad.append(i)
            return bad,[ret[k] for k in sorted(ret)]
        bad,groups=min((group(i) for i in range(m)),key=lambda z:len(z[0]))
        for a,b in combinations(groups,2):
            for i in a:
                for j in b:
                    f=[tab[i][z]-tab[j][z] for z in range(l,r)]
                    assert f==sorted(f)
        for G in groups:
            for i in G:
                for j in range(l,r):
                    assert (i,j) not in seen
                    seen.add((i,j))
        if groups:
            cols=[j for j in range(l,r) if rng.random()<.9]
            w=[rng.randrange(-8,9) for _ in range(s)]
            for h in [1,2,4]: test_split(tab,groups,cols,w,h)
        if bad:
            assert r-l>1
            mid=(l+r)//2
            rec(bad,l,mid)
            rec(bad,mid,r)
    rec(list(range(t)),0,s)
    assert len(seen)==t*s
    counts["rectangles"]+=1

if __name__=="__main__":
    if not __debug__: raise RuntimeError("Enable Python assertions")
    for i in range(30):
        D,orders,B=grid(rng.randrange(5,9))
        test_orders(D,orders,B)
        I=[v for v in range(len(D)) if v not in B]
        for matrix in [D,list(zip(*D))]:
            tab=[[matrix[v][b] for b in B] for v in I]
            for m in [1,2,4,7]: test_groups(tab,m)
    assert min(counts.values())>0
    print("PASS",dict(counts))
