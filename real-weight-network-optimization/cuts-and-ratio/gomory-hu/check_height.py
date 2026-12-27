"""Independent exact checks of the height rule and simultaneous isolations.
Enumerate cuts and the two-label local tests. No implementation of PGY needed.
Run with CPython 3.10+ without -O.
"""
from itertools import combinations, product
from random import Random
from argparse import ArgumentParser
from collections import Counter
from check_pivot import enumerate_graph, members

def bits(I):
    return sum(1<<i for i in I)

def buckets(L):
    order=sorted(L,key=L.get,reverse=True)
    B=[]
    for i in order:
        if not B or 102*L[i]<=100*a:
            a=L[i]
            B.append([])
        B[-1].append(i)
    return B

def split(B,e):
    pairs=[]
    i=0
    if e==0:
        pairs.append((B[0],B[0]))
        i=1
    while i<len(B):
        nxt=B[i+1] if i+1<len(B) else []
        pairs.append((B[i]+nxt,nxt))
        i+=2
    return [(bits(A),bits(U)) for A,U in pairs]

def submasks(b):
    x=b
    while x:
        yield x
        x=(x-1)&b

def compute(blocks,full,s,c):
    prior=1<<s
    tbl=[]
    heights=[]
    for i,(A,U) in enumerate(blocks):
        F=full^(prior|A)
        def possible(q):
            P=bits(v for j,y in enumerate(heights) if y>=q for v in members(blocks[j][0]))
            if not P: return False
            return any(c[F|P|X]<c[F|P] for X in submasks(A))
        good=[q for q in range(1,i+1) if possible(q)]
        assert good==list(range(1,1+len(good)))
        heights.append(1+len(good))
        tbl.append((A,F))
        prior|=A
    active=set(range(len(blocks)))
    layered=[0]*len(blocks)
    while active:
        new=set()
        P=0
        for j,(A,F) in enumerate(tbl):
            if j in active: layered[j]+=1
            if P and any(c[P|F|X]<c[P|F] for X in submasks(A)): new.add(j)
            if j in active: P|=A
        assert new<active
        active=new
    assert heights==layered
    return heights

def test(n,E,rng,stats):
    lam,M=enumerate_graph(n,E)
    if min(lam[0])==0: return
    full=(1<<n)-1
    c=[sum(w for a,b,w in E if (A>>a^A>>b)&1) for A in range(1<<n)]
    stats['connected_graphs']+=1
    for s in range(n):
        L={v:lam[s][v]*rng.randint(99,100) for v in range(n) if v!=s}
        B=buckets(L)
        for e in (0,1):
            A=split(B,e)
            h=compute(A,full,s,c)
            stats['max_height']=max(stats['max_height'],max(h))
            stats['passes']+=1
            for i,(X,U) in enumerate(A):
                for t in members(U):
                    for j,(Y,_) in enumerate(A):
                        if j!=i and Y&M[t][s]:
                            assert j>i and h[j]>h[i]
            for level in set(h):
                groups=[U for i,(_,U) in enumerate(A) if U and h[i]==level]
                forbidden=sum(groups)+(1<<s)
                seen=0
                if len(groups)>1: stats['multi_bucket_batches']+=1
                for U in groups:
                    S=min((X for X in range(1<<n) if X&forbidden==U),key=lambda X:(c[X],X.bit_count()))
                    assert not S&seen
                    seen|=S
                    for t in members(U):
                        assert M[t][s]&S==M[t][s]
                        choices=[X for X in submasks(S) if X>>t&1]
                        assert min(choices,key=lambda X:(c[X],X.bit_count()))==M[t][s]
                        Z=rng.randrange(1<<n)
                        assert min((c[X],(X&Z).bit_count()) for X in choices)==(lam[t][s],(M[t][s]&Z).bit_count())
                        stats['target_checks']+=1

def obstruction(r):
    # Scaled by 8. The optional small extra cycle of the note is omitted.
    E=[]
    x=lambda i:1+i
    y=lambda i:1+r+i
    u=lambda i:1+2*r+i
    a=[16*4**(r-1-i) for i in range(r)]
    for i,w in enumerate(a):
        E.extend([(0,x(i),8*((w if i else 2*w)+1)),(0,y(i),32*w),
                  (0,u(i),24),(u(i),x(i),1)])
        if i: E.append((x(i-1),x(i),8*w))
        for d in (1,2): E.append((u(i),u((i+d)%r),8))
    for i in range(9*r): E.append((0,1+3*r+i,128*a[0]))
    return 1+12*r,E

def stress(r):
    n,E=obstruction(r)
    g=[Counter() for _ in range(n)]
    for a,b,w in E:
        g[a][b]+=w
        g[b][a]+=w
    assert all(g[v][0]>max(w for b,w in g[v].items() if b) if len(g[v])>1 else g[v][0]>0 for v in range(1,n))
    L={v:sum(g[v].values()) for v in range(1,n)}
    # Calculate block heights independently via the single x witness where
    # applicable. This proves a lower bound, not the exact height.
    for e in (0,1):
        A=split(buckets(L),e)
        loc={v:i for i,(X,_) in enumerate(A) for v in members(X)}
        for x in range(2,r):
            assert loc[x-1]<loc[x]<loc[x+1]
            assert 2*(g[x][x-1]+g[x][x+1])>L[x]
    print('analytic family: r',r,'n',n,'m',len(E),'H >=',r-1,'sum(p) >=',2*r*(r//2))

def main():
    if not __debug__: raise RuntimeError('Assertions required')
    p=ArgumentParser()
    p.add_argument('--seed',type=int,default=123461)
    p.add_argument('--random',type=int,default=200)
    args=p.parse_args()
    rng=Random(args.seed)
    stats=Counter()
    for W in product((0,1,4,19),repeat=6):
        test(4,[(i,j,w) for (i,j),w in zip(combinations(range(4),2),W) if w],rng,stats)
    for _ in range(args.random):
        n=rng.randrange(5,10)
        E=[(i,j,1<<rng.randrange(0,36)) for i,j in combinations(range(n),2) if j==i+1 or rng.randrange(4)==0]
        test(n,E,rng,stats)
    print('seed',args.seed,'random',args.random,dict(stats))
    for r in (5,20,100,500): stress(r)
    print('PASS')

if __name__=='__main__': main()
