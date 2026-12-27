"""Independent checks of the width-doubling rule and hidden-tree separation.
Run from this directory, or use python -B outputs/check_width.py.
"""
from itertools import combinations
from random import Random
from collections import Counter
from check_parity import mats,kruskal
from check_batches import mincirculation,Box

def width(n,sets):
    nodes=list(sets)+[frozenset(range(n))]
    counts=Counter()
    for subset in [frozenset([x]) for x in range(n)]+nodes[:-1]:
        counts[min((s for s in nodes if subset<s),key=len)]+=1
    return max(counts.values())

def trial(c,n,p,ct):
    a={e:v+p[e[0]]+p[e[1]] for e,v in c.items()}
    gap,r,A,_=kruskal(n,a)
    order=sorted([s for s in gap if len(s)%2],key=lambda x:(-gap[x],sorted(x)))
    v=tuple(range(n))
    widths=[width(n,order[:i]) for i in range(len(order)+1)]
    assert widths==sorted(widths,reverse=True)
    roots=v if n%2 else (None,)
    candidates={}
    for x in roots:
        candidates[x]=[(sum(c[e] for e in m),m) for m in mats(tuple(i for i in v if i!=x))
                       if all(e in c for e in m)]
    true={x:min(u for u,m in candidates[x]) for x in roots}
    lower={x:A-sum(p)+ (p[x]+sum(g for s,g in gap.items() if len(s)%2==0 and x in s)
                         if n%2 else 0) for x in roots}
    G=max(true[x]-lower[x] for x in roots)
    b=widths[sum(gap[s]>G for s in order)]
    w=2
    while True:
        if widths[-1]<=w:
            k=next(i for i,u in enumerate(widths) if u<=w)
            if not k: break
            T=gap[order[k-1]]
            def ok(m,x):
                if any(r[e]>=T for e in m): return False
                for s in order[:k]:
                    if sum((i in s)!=(j in s) for i,j in m)!=int(x not in s): return False
                if n%2==0:
                    for s,g in gap.items():
                        if g>=T and len(s)%2==0 and any((i in s)!=(j in s) for i,j in m):
                            return False
                return True
            best={x:min((u for u,m in candidates[x] if ok(m,x)),default=None) for x in roots}
            if all(best[x] is not None and best[x]<lower[x]+T for x in roots):
                assert best==true
                assert all(ok(m,x) for x in roots for u,m in candidates[x] if u==true[x])
                ct['accepted_restricted']+=1
                break
            ct['rejected_trials']+=1
        assert w<b
        w=min(n,2*w)
    assert w<2*b
    ct['width_instances']+=1

def hidden(groups,merges,rng,ct):
    # Arbitrarily signed shifts. All good edges between sibling blocks have independent noise.
    n=3*groups
    phi=[rng.randint(-10**7,10**7) for _ in range(n)]
    tree=[frozenset(range(3*j,3*j+3)) for j in range(groups)]
    levels={s:0 for s in tree}
    for j in merges:
        members=tree[:j]
        s=frozenset.union(*members)
        levels[s]=max(levels[t] for t in members)+10*n*n+1
        tree[:j]=[s]
    assert len(tree)==1
    c={}
    h0={}
    for u,v in combinations(range(n),2):
        S=min((s for s in levels if {u,v}<=s),key=len)
        h0[u,v]=levels[S]
        c[u,v]=phi[u]+phi[v]+h0[u,v]+rng.randint(-1,1)
    leaves=[Box(i) for i in range(n)]
    mincirculation(c,leaves,False)
    assert all(abs(t.p-phi[t.i])<=n+1 for t in leaves)
    a={(u,v):c[u,v]-leaves[u].p-leaves[v].p for u,v in c}
    gap,r,A,_=kruskal(n,a)
    A0=kruskal(n,h0)[2]
    xi=2*n+3
    assert abs(A-A0)<=n*xi/2
    assert all(s in gap and gap[s]>n*xi for s in levels if len(s)<n)
    assert width(n,[s for s,g in gap.items() if len(s)%2 and g>n*xi])<=max(3,*merges)
    ct['hidden_instances']+=1

if __name__=='__main__':
    rng=Random(17001)
    ct=Counter()
    for n in range(4,10):
        for _ in range(40):
            c={(i,j):rng.randint(-4,6)+rng.choice([0,0,0,70]) for i,j in combinations(range(n),2)}
            trial(c,n,[rng.randint(-3,3) for i in range(n)],ct)
    for groups,merges in [(2,[2]),(3,[3]),(4,[3,2]),(7,[3,3,3]),(8,[3,3,3,2])]:
        for _ in range(5): hidden(groups,merges,rng,ct)
    print('Width and hidden hierarchy passed.', dict(ct))
