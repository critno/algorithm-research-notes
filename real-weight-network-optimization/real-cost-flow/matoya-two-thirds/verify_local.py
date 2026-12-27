"""Reproduce local finite checks in the accompanying research notes.

Pure Python >=3.9, standard library only. This tests invariants, not the full
matching solver. All pruning decisions use the actual sparse-cut threshold
from note 05. Large bundles of identical records are stored by multiplicity.
"""
from fractions import Fraction as F
from itertools import combinations
from random import Random

rng = Random(16271)

def subsets(v):
    for r in range(1, len(v)):
        yield from map(frozenset, combinations(v, r))

def boundary(edges, s):
    return sum((u in s) != (v in s) for u, v in edges)

def expansion(n, edges):
    return min(F(boundary(edges, s), min(len(s), n - len(s))) for s in subsets(range(n)))

def replacement():
    macro = [(0,1),(2,3),(3,4),(0,2),(1,3)]
    star = [(0,i) for i in range(1,6)]
    assert expansion(5,macro) == expansion(6,star) == 1
    edges = [(6*i+u,6*i+v) for i in range(5) for u,v in star]
    edges += [(6*i+k,6*j+k) for i,j in macro for k in range(6)]
    s = set(range(12)) | {6*i+1 for i in range(2,5)}
    assert len(s) == 15 and boundary(edges,s) == 13
    print('06: both input expansions = 1, exhibited output cut = 13/15')

def pair_tree(b):
    n = 1 << b
    cost, mate = {}, {}
    for k in range(1,b+1):
        z = 1 << k
        for lo in range(0,n,z):
            right = list(range(lo+z//2,lo+z))
            rng.shuffle(right)
            for u,v in zip(range(lo,lo+z//2),right):
                mate[u,k],mate[v,k]=v,u
                cost[u,v]=rng.randrange(-10,11)*rng.choice([1,1,1<<35])
    use = {e:0 for e in cost}
    def path(i,a,k,record=False):
        value=0
        while k:
            if (i^a) & (1<<(k-1)):
                j = mate[i,k]
                e=min(i,j),max(i,j)
                if record:
                    use[e]+=1
                value+=cost[e] if i<j else -cost[e]
                i=j
            k-=1
        assert i==a
        return value
    matrix=[[path(v,a,b,True) for v in range(n)] for a in range(n)]
    assert all(count==n for count in use.values())
    for k in range(1,b+1):
        z=1<<k
        for lo in range(0,n,z):
            for a in range(lo,lo+z):
                ref=sorted(path(v,a,k)-path(v,lo,k) for v in range(lo,lo+z))
                assert sorted(x-y for x,y in zip(matrix[a],matrix[lo]))==[v for v in ref for _ in range(n//z)]
    def error(p,t):
        return sum(min(t,abs(c-p[u]+p[v])) for (u,v),c in cost.items())
    for t in (1,4,1<<20,1<<50):
        def metric(a,j):
            vals=[u-v for u,v in zip(matrix[a],matrix[j])]
            return sum(min(t,abs(u-v)) for u in vals for v in vals)
        def winner(lo,z):
            if z==1:
                return lo
            j=winner(lo,z//2)
            k=winner(lo+z//2,z//2)
            return min((j,k),key=lambda r:sum(metric(r,a) for a in range(lo,lo+z)))
        p=matrix[winner(0,n)]
        for x in matrix+[[rng.randrange(-17,18) for _ in range(n)] for _ in range(3)]:
            delta=[u-v for u,v in zip(p,x)]
            assert min(sum(min(t,abs(q-a)) for q in delta) for a in delta)<=(4*b+2)*error(x,t)
            assert error(p,t)<=(1+b*(4*b+2))*error(x,t)

def row_growth(h,depth):
    row={0:True}
    next_id=1
    for k in range(1,depth+1):
        updated={}
        for j,ordinary in row.items():
            if ordinary:
                for t in range(2*h):
                    updated[next_id]=(t%2==0)
                    next_id+=1
            else:
                updated[j]=False
        row=updated
        assert sum(row.values())==h**k
        assert len(row)==h**k+sum(h**i for i in range(1,k+1))
    print('04: distinct signed columns for h=%d and depth=%d: %d'%(h,depth,len(row)))

def cap(seed, cascade=False):
    # Each vertex pair in a module carries many identical internal records.
    # The first pass visits small units last, except a chosen scale which
    # demonstrates a genuine capped transfer. Remaining ties vary by seed.
    rnd=Random(seed)
    L=32
    d=14*L
    C=4
    b=8*L
    rho=2**12*b*(d+1)*C
    verts=frozenset(range(6))
    edges=[(0,1,1<<10,2*rho),(2,3,1<<11,2*rho),(4,5,1<<8,2*rho),
           (1,2,1<<6,1),(3,4,1<<7,1),(5,0,1<<5,1)]
    if cascade:
        edges=[(u,v,w,rho//6) for u,v,w,m in edges[:3]]+[(u,v,32,1) for u,v,w,m in edges[3:]]
    N=len(verts)+sum(m for _,_,_,m in edges)
    assert N<=1<<(2*L)
    P=[1+sum(m for u,v,w,m in edges if x in (u,v)) for x in verts]
    tau=[F(1<<(5*L),1<<j) for j in range(d+1)]
    n=[[min(C,w//t) for u,v,w,m in edges] for t in tau]
    groups=[[verts] for _ in tau]
    groups[0]=[frozenset({v}) for v in verts]
    mass=[[4*C*p for p in P] for _ in tau]
    active=set(range(len(edges)))
    promoted=set()
    deleted=set()
    past=[0]*(d+1)
    light=[0]*(d+1)
    events=0
    def cross(e,U):
        u,v,_,_=edges[e]
        return (u in U)!=(v in U)
    def split(j,X,U):
        nonlocal events
        cut=[e for e in active if edges[e][0] in X and edges[e][1] in X and cross(e,U)]
        total=sum(edges[e][3]*n[j][e] for e in cut)
        a=sum(mass[j][v] for v in U)
        h=sum(mass[j][v] for v in X-U)
        if rho*total>min(a,h):
            return False
        groups[j].remove(X)
        groups[j].extend([U,X-U])
        past[j]+=total
        light[j]+=min(a,h)
        for e in cut:
            u,v,w,m=edges[e]
            if n[j][e]==C:
                active.remove(e)
                promoted.add(e)
            else:
                for i in range(1,min(d,j+1)+1):
                    for x in (u,v):
                        mass[i][x]+=C*(n[j][e]+1)*m
        events+=1
        assert rho*past[j]<=light[j]<=b*sum(mass[j])
        assert past[j]*256<=N
        return True
    def repair(j):
        for X in groups[j]:
            for U in subsets(sorted(X)):
                if split(j,X,U):
                    return True
        return False
    order=list(range(1,d+1))
    rnd.shuffle(order)
    # For half the trials create an uncapped positive boundary first.
    if not cascade and seed%2:
        assert split(5*L-5,verts,frozenset((0,1)))
    if not cascade and seed%3==0:
        active.remove(4)
        deleted.add(4)
    while True:
        changed=False
        for j in order:
            while repair(j):
                changed=True
        if not changed:
            if cascade and not deleted:
                assert active==set(range(6)) and not promoted
                deleted.add(4)
                active.remove(4)
                continue
            break
    if cascade:
        assert promoted=={3,5} and deleted=={4} and active=={0,1,2}
    assert not active&promoted and active|promoted==set(range(len(edges)))-deleted
    assert promoted
    assert 256*C*sum(edges[e][3] for e in promoted)<=d*N
    degree=[[0]*len(verts) for _ in tau]
    for j in range(d+1):
        owner={v:i for i,U in enumerate(groups[j]) for v in U}
        for e in active:
            u,v,w,m=edges[e]
            if owner[u]!=owner[v]:
                assert n[j][e]<C
                degree[j][u]+=w*m
                degree[j][v]+=w*m
    assert sum(degree[-1])==0
    future=[0]*len(verts)
    for j in range(d,0,-1):
        assert 2*sum(mass[j])<1<<b
        for x in verts:
            future[x]=max(future[x],degree[j][x])
            assert future[x]*C<=tau[j]*mass[j][x]
            assert degree[j-1][x]*C<=2*tau[j]*mass[j][x]
    return events,len(promoted)

if __name__=='__main__':
    replacement()
    row_growth(3,8)
    for b in range(1,5):
        for _ in range(10):
            pair_tree(b)
    print('01: 40 recursive pairings, four thresholds each, exact full-table scores')
    result=[cap(seed) for seed in range(8)]
    print('05: eight 448-scale runs (legal splits, promoted records):',result)


    trial=[cap(seed,True) for seed in range(3)]
    print('05: zero initial promotions, delete one edge, two new promotions:',trial)
