"""Exhaustive tests of (2), (3) and gluing. Python 3.10+, stdlib only."""
from itertools import combinations, product
from collections import Counter
from random import Random
from argparse import ArgumentParser
from check_sweep import key, quotient, oracle, route, cost, best

def partitions(V):
    if not V:
        yield []
        return
    a=min(V)
    for P in partitions(V-{a}):
        yield P+[{a}]
        for i in range(len(P)):
            yield P[:i]+[P[i]|{a}]+P[i+1:]

def test(g,n,s,rng,stats):
    V=set(range(n))
    def w(v,X):
        return sum(g.get(key(v,x),0) for x in X)
    def violation(P):
        return [(i,j) for i,A in enumerate(P) for j,B in enumerate(P)
                if i!=j and any(w(v,B)>w(v,{s}) for v in A)]
    def passes(P):
        for A in P:
            p={v:max((w(v,B) for B in P if A!=B),default=0) for v in A}
            for l in range(1,len(A)+1):
                for U in combinations(A,l):
                    X=set(U)
                    if sum(p[v]-w(v,{s})-w(v,A-X) for v in X)>0:
                        return False
        return True
    opt={key(u,v):best(g,V,u,v)[0] for u,v in combinations(V,2)}
    R=[{v} for v in V-{s}]
    while bad:=violation(R):
        i,j=rng.choice(bad)
        R[i]|=R[j]
        del R[j]
    for P in partitions(V-{s}):
        stats['partitions']+=1
        good=not violation(P)
        if good:
            assert all(any(A<=B for B in P) for A in R)
            assert passes(P)
        if not passes(P) or len(P)==1: continue
        stats['glued']+=1
        if not good: stats['strict_gain_over_row_test']+=1
        T={v:{} for v in V}
        for A in P:
            names=[s]+sorted(A)
            f={v:(names.index(v) if v in A else 0) for v in V}
            H=quotient(g,f)
            W=set(range(len(names)))
            J,_=oracle(H,W,len(W))
            for a in J:
                for b,c in J[a].items(): T[names[a]][names[b]]=c
        for u in V:
            d=route(T,u)
            assert len(d)==n-1
            for v,c in T[u].items():
                assert cost(g,{a for a in d if d[a]==v})==opt[key(u,v)]==c
                stats['oriented_edge_checks']+=1
            todo=[(u,None,float('inf'))]
            while todo:
                a,p,m=todo.pop()
                if a!=u: assert m==opt[key(u,a)]
                todo.extend((v,a,min(m,c)) for v,c in T[a].items() if v!=p)

def main():
    if not __debug__: raise RuntimeError('Assertions required')
    p=ArgumentParser()
    p.add_argument('--seed',type=int,default=243)
    p.add_argument('--random',type=int,default=48)
    a=p.parse_args()
    rng=Random(a.seed)
    stats=Counter()
    for W in product((0,1,2),repeat=6):
        g=dict(zip(combinations(range(4),2),W))
        for s in range(4): test(g,4,s,rng,stats)
    for _ in range(a.random):
        n=rng.randint(5,7)
        g={p:rng.randrange(13) for p in combinations(range(n),2)}
        test(g,n,rng.randrange(n),rng,stats)
    print('seed',a.seed,'random',a.random,dict(stats))
    assert stats['strict_gain_over_row_test']>0
    print('PASS')

if __name__=='__main__': main()
