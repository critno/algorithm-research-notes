"""Exact 11-class induced/non-induced four-vertex conversion."""
from itertools import permutations,combinations
from math import comb
import random
E4=list(combinations(range(4),2));PI=list(permutations(range(4)))
def perm_mask(m,p):
    return sum(1<<E4.index(tuple(sorted((p[a],p[b])))) for i,(a,b) in enumerate(E4) if m>>i&1)
canon=[min(perm_mask(m,p) for p in PI) for m in range(64)]
types=sorted(set(canon),key=lambda m:(m.bit_count(),m))
assert len(types)==11
ix={m:i for i,m in enumerate(types)}
def name(m):
    k=m.bit_count();d=[0]*4
    for i,(a,b) in enumerate(E4):
        if m>>i&1:d[a]+=1;d[b]+=1
    d=sorted(d)
    return {0:'empty',1:'edge',5:'diamond',6:'K4'}[k] if k in (0,1,5,6) else (
       ('matching' if d==[1,1,1,1] else 'wedge_iso') if k==2 else
       ('claw' if d==[1,1,1,3] else ('triangle_iso' if d==[0,2,2,2] else 'P4')) if k==3 else
       ('C4' if d==[2,2,2,2] else 'paw'))
names=list(map(name,types))
B=[[0]*11 for _ in range(11)]
for j,m in enumerate(types):
    s=m
    while True:
        B[ix[canon[s]]][j]+=1
        if not s:break
        s=(s-1)&m
assert all(B[i][i]==1 and all(B[i][j]==0 for j in range(i)) for i in range(11))
def convert(C):
    I=[0]*11
    for i in reversed(range(11)):I[i]=C[i]-sum(B[i][j]*I[j] for j in range(i+1,11))
    return I
for m in range(64):
    j=ix[canon[m]]
    I=convert([B[i][j] for i in range(11)])
    assert I==[int(i==j) for i in range(11)]
print('pattern order',names)
for row in B:print(' '.join(map(str,row)))

def actual(G):
    I=[0]*11
    for S in combinations(range(len(G)),4):
        m=sum(1<<i for i,(a,b) in enumerate(E4) if S[b] in G[S[a]])
        I[ix[canon[m]]]+=1
    return I
def formula(G):
    n=len(G);es=[(a,b) for a in range(n) for b in G[a] if a<b];m=len(es)
    W=sum(comb(len(r),2) for r in G)
    tri=[(a,b,c) for a,b,c in combinations(range(n),3) if b in G[a] and c in G[a] and c in G[b]]
    C={'empty':comb(n,4),'edge':m*comb(n-2,2),'matching':comb(m,2)-W,'wedge_iso':W*(n-3),
       'P4':sum(a!=b for u,v in es for a in G[u]-{v} for b in G[v]-{u}),
       'claw':sum(comb(len(r),3) for r in G),'triangle_iso':len(tri)*(n-3),
       'paw':sum(sum(len(G[w]-set(t)) for w in t) for t in tri),
       'C4':sum(comb(len(G[a]&G[b]),2) for a,b in combinations(range(n),2))//2,
       'diamond':sum(comb(len(G[a]&G[b]),2) for a,b in es),
       'K4':sum(all(b in G[a] for a,b in combinations(S,2)) for S in combinations(range(n),4))}
    return [C[s] for s in names]
rng=random.Random(72331);checks=0;subsets=0
for rep in range(90):
    n=rng.randrange(4,13);G=[set() for _ in range(n)]
    for t in range(55):
        a,b=rng.sample(range(n),2)
        if b in G[a]:G[a].remove(b);G[b].remove(a)
        else:G[a].add(b);G[b].add(a)
        I=actual(G);C=formula(G)
        assert C==[sum(B[i][j]*I[j] for j in range(11)) for i in range(11)]
        assert convert(C)==I and sum(I)==comb(n,4)
        checks+=1;subsets+=comb(n,4)
print('64 exhaustive labeled four-vertex graphs; dynamic graphs',checks,'four-subsets',subsets)
print('ALL 11-CLASS INDUCED CONVERSION CHECKS PASSED')
