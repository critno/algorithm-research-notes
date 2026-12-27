"""Finite checks for G09 §2. Standard Python, direct search for all cuts."""
from collections import Counter
from fractions import Fraction as Q
from random import Random

stat = Counter()


def submasks(A):
    U = A
    while True:
        yield U
        if not U:
            break
        U = (U-1) & A


def trial(n, E, B, P):
    psi = Q(1,B*P)
    V = (1 << n)-1
    edges = [(1 << i,1 << j) for i,j in E if i!=j]
    degree = [sum(bool(v & X) for e in edges for v in e) for X in range(V+1)]
    def cut(X,T):
        return sum(bool((i & X and j & T) or (i & T and j & X)) for i,j in edges)
    def mass(A,X):
        return degree[X]+B*cut(X,V^A)
    def expanded(A,T,phi):
        return all(cut(X,T^X)>=phi*min(mass(A,X),mass(A,T^X)) for X in submasks(T))
    def components(A):
        while A:
            T = A & -A
            while True:
                old = T
                for i,j in edges:
                    if (i & A) and (j & A) and (i|j) & T:
                        T |= i|j
                if old==T:
                    break
            yield T
            A ^= T
    depth = M = 0
    out = []
    def divide(A,h):
        nonlocal depth,M
        depth = max(depth,h)
        for L in components(A):
            if L.bit_count()==1:
                out.append(L)
                continue
            W = mass(L,L)
            # Brute-force a legal WeightedBalCutPrune choice for alpha = 1.
            ds = []
            for U in submasks(L):
                w = mass(L,U)
                if 2*w>W or cut(U,L^U)>psi*w:
                    continue
                if 3*w>=W or expanded(L,L^U,psi):
                    ds.append((w,U))
            w,D = min(ds,key=lambda item:(not item[0],item[0]))
            if 10*w>=W:
                stat["split"] += 1
                M += cut(D,L^D)
                divide(D,h+1)
                divide(L^D,h+1)
                continue
            def obj(U):
                return cut(U,L^U)+psi*mass(L,U)/4
            S = min((D|X for X in submasks(L^D)),key=obj)
            T = L^S
            assert 2*mass(L,S)<=W and cut(S,T)<=cut(D,L^D)
            stat["trim"] += int(bool(D))
            stat["enlarge"] += int(S!=D)
            for X in submasks(T):
                a,b = cut(X,T^X),cut(X,S)
                assert b<=a+psi*mass(L,X)/4
                if 2*mass(L,X)<=mass(L,T):
                    assert a+b>=psi*mass(L,X)
                    assert 8*a>=3*psi*mass(L,X)
                    assert 6*a>=psi*mass(T,X)
                    stat["trimmed_cuts"] += 1
            out.append(T)
            M += cut(S,T)
            divide(S,h+1)
    divide(V,1)
    assert sum(out)==V and sum(L.bit_count() for L in out)==n
    assert M==sum(cut(X,V^X) for X in out)//2
    assert M<=depth*psi*(2*len(edges)+2*B*M)
    if depth*4<=P:
        assert B*M<=len(edges)
        stat["coarsening"] += 1
    assert all(expanded(X,X,psi/6) for X in out)
    stat["trials"] += 1
    stat["parts"] += len(out)


if __name__ == "__main__":
    rng = Random(709271)
    trial(5,[(0,1)]*3+[(1,2)]*2+[(2,3)]+[(3,4)]*60,2,2)
    for _ in range(80):
        links = rng.randrange(2,5)
        far = rng.randrange(1,links)
        trial(5,[(0,1)]*(2*links)+[(1,2)]*links+[(2,3)]*far+[(3,4)]*140,2,2)
    for _ in range(900):
        n = rng.randint(2,8)
        E = [(rng.randrange(n),rng.randrange(n)) for _ in range(rng.randrange(1,3*n))]
        trial(n,E,rng.choice([2,3,4]),rng.choice([2,4,8]))
    print(dict(stat))
