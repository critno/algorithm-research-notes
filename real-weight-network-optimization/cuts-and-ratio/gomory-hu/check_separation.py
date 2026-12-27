"""Check the two-center-rule separation of section 6.1 using integer scaling.
No graph cuts are enumerated beyond the 2-vertex cells of the proposed cover.
"""
from collections import Counter
from check_height import obstruction

def verify(r):
    n,E=obstruction(r)
    a1=16*4**(r-1)
    E.extend((0,n+i,128*a1) for i in range(4))
    q=n+4
    n=q+1
    # The old weights already have a factor 8.
    scale=100*(q-1)
    E=[(a,b,w*scale) for a,b,w in E]+[(q,b,8) for b in range(1,q)]
    g=[Counter() for _ in range(n)]
    for a,b,w in E:
        g[a][b]+=w
        g[b][a]+=w
    assert sum(g[q].values())*100==8*scale and g[q][0]==0
    assert (3*n+3)//4==9*r+5
    min_forced=n-1
    for c in range(n):
        parent=list(range(n))
        def find(i):
            while i!=parent[i]:
                parent[i]=parent[parent[i]]
                i=parent[i]
            return i
        for v in range(n):
            if v==c or g[v][c]: continue
            for u in g[v]:
                parent[find(u)]=find(v)
        size=max(Counter(find(i) for i in range(n) if i!=c).values())
        min_forced=min(min_forced,size)
        assert size>=n-7
    z=1+3*r
    owner={v:(z if v==q else v) for v in range(1,n)}
    p={}
    for v in owner:
        rows=Counter()
        for u,w in g[v].items():
            if u and owner[u]!=owner[v]: rows[owner[u]]+=w
        p[v]=max(rows.values(),default=0)
    assert p[q]==8 and p[z]==0
    for A in [{z,q}]+[{v} for v in range(1,q) if v!=z]:
        for X in [A]+[{v} for v in A]:
            assert sum(p[v] for v in X)<=sum(g[v][0]+sum(g[v][u] for u in A-X) for v in X)
    print('r',r,'n',n,'minimum forced size via zero rows',min_forced,'verified flow-cell bound',2)

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Assertions required')
    for r in (5,12,40,100): verify(r)
    print('PASS')
