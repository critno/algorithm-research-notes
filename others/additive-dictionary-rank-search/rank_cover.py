"""Deterministic reference implementation for [2]-sumset cover.

The solver uses only rational elimination and graph feasibility. It supports
positive integers (modulus=None) and residues modulo any positive integer.
It is intended for small k, not an optimized solver.
"""
from fractions import Fraction
from itertools import combinations, combinations_with_replacement
from collections import deque

def _reduce(v, basis):
    v = list(map(Fraction, v))
    implied = Fraction(0)
    for pivot, row, rhs in basis:
        a = v[pivot]
        if a:
            v = [x-a*y for x,y in zip(v,row)]
            implied += a*rhs
    return v, implied

def _add(v, rhs, basis):
    v, implied = _reduce(v,basis)
    rhs = Fraction(rhs)-implied
    pivot = next((i for i,x in enumerate(v) if x),None)
    if pivot is None:
        return basis if rhs==0 else None
    a = v[pivot]
    v = [x/a for x in v]
    rhs /= a
    out=[]
    for j,row,z in basis:
        a=row[pivot]
        if a:
            row=[x-a*y for x,y in zip(row,v)]
            z-=a*rhs
        out.append((j,row,z))
    out.append((pivot,v,rhs))
    return sorted(out)

def _graph_solve(k, eqs, lo, hi):
    adj=[[] for _ in range(k)]
    unary=[[] for _ in range(k)]
    for ids,y in eqs:
        if len(ids)==1:
            unary[ids[0]].append((1,y))
        elif ids[0]==ids[1]:
            unary[ids[0]].append((2,y))
        else:
            i,j=ids
            adj[i].append((j,y))
            adj[j].append((i,y))
    val=[None]*k
    sign=[0]*k
    shift=[0]*k
    for root in range(k):
        if sign[root]: continue
        sign[root]=1
        q=deque([root]); nodes=[]
        lower,upper=lo,hi
        fixed=None
        def constrain(a,b):
            nonlocal fixed
            if a==0: return b==0
            t=Fraction(b,a)
            if t.denominator!=1: return False
            t=int(t)
            if fixed is not None and fixed!=t: return False
            fixed=t
            return True
        while q:
            i=q.popleft(); nodes.append(i)
            s,b=sign[i],shift[i]
            if s==1:
                lower=max(lower,lo-b); upper=min(upper,hi-b)
            else:
                lower=max(lower,b-hi); upper=min(upper,b-lo)
            if lower>upper: return None
            for a,z in unary[i]:
                if not constrain(a*s,z-a*b): return None
            for j,z in adj[i]:
                if not sign[j]:
                    sign[j]=-s; shift[j]=z-b
                    q.append(j)
                elif not constrain(s+sign[j],z-b-shift[j]):
                    return None
        t=lower if fixed is None else fixed
        if not lower<=t<=upper: return None
        for i in nodes:
            val[i]=sign[i]*t+shift[i]
    return val

def solve(Y, k, modulus=None):
    """Return (seed vector, dictionary target -> tuple of seed indices), or None."""
    if k<0: raise ValueError("negative k")
    if modulus is not None:
        if modulus<1: raise ValueError("nonpositive modulus")
        Y=sorted(set(y%modulus for y in Y))
        lo,hi=0,modulus-1
    else:
        Y=sorted(set(Y))
        if any(y<=0 for y in Y): raise ValueError("expected positive targets")
        lo,hi=1,max(Y,default=1)
    if not Y: return ([],{})
    if k==0 or len(Y)>k*(k+3)//2: return None
    def row(ids):
        c=[0]*k
        for i in ids: c[i]+=1
        return c
    def candidates(d):
        return [(i,) for i in range(d)]+list(combinations_with_replacement(range(d),2))
    def matches(v,y):
        return v.denominator==1 and (int(v)==y if modulus is None else int(v)%modulus==y)
    def rec(basis,d,eqs):
        forced={}
        for ids in candidates(d):
            r,v=_reduce(row(ids),basis)
            if not any(r) and v.denominator==1:
                w=int(v) if modulus is None else int(v)%modulus
                forced.setdefault(w,ids)
        y=next((y for y in Y if y not in forced),None)
        if y is None:
            x=_graph_solve(k,eqs,lo,hi)
            if x is None: return None
            recipes={y:forced[y] for y in Y}
            assert all(matches(Fraction(sum(x[i] for i in ids)),y) for y,ids in recipes.items())
            return x,recipes
        if len(basis)==k: return None
        choices=candidates(d)
        if d<k:
            choices += [(d,), (d,d)] + [(i,d) for i in range(d)]
        if d+1<k:
            choices += [(d,d+1)]
        for ids in choices:
            c=row(ids); r,v=_reduce(c,basis)
            if not any(r): continue
            nd=max(d,max(ids)+1)
            rhs_options=[y] if modulus is None else [y,y+modulus]
            for rhs in rhs_options:
                nb=_add(c,rhs,basis)
                if nb is None: continue
                if _graph_solve(k,eqs+[(ids,rhs)],lo,hi) is None: continue
                ans=rec(nb,nd,eqs+[(ids,rhs)])
                if ans is not None: return ans
        return None
    return rec([],0,[])

def brute(Y,k,modulus=None):
    if modulus is not None:
        Y=set(y%modulus for y in Y); vals=range(modulus)
    else:
        Y=set(Y); vals=range(1,max(Y,default=1)+1)
    if not Y: return True
    for X in combinations_with_replacement(vals,k):
        S=set(X)|{a+b for a,b in combinations_with_replacement(X,2)}
        if modulus is not None: S={x%modulus for x in S}
        if Y<=S: return True
    return False

if __name__=="__main__":
    import random
    rng=random.Random(20261226)
    checks=0
    for M in [4,5,6]:
        for k in [1,2,3]:
            for mask in range(1,1<<M):
                Y=[i+1 for i in range(M) if mask>>i&1]
                assert (solve(Y,k) is not None)==brute(Y,k),(Y,k)
                checks+=1
                Y=[i for i in range(M) if mask>>i&1]
                assert (solve(Y,k,M) is not None)==brute(Y,k,M),(Y,k,M)
                checks+=1
    for _ in range(150):
        M=rng.randrange(5,12); k=rng.randrange(1,4)
        Y=rng.sample(range(1,M+1),rng.randrange(1,M+1))
        assert (solve(Y,k) is not None)==brute(Y,k),(Y,k)
        checks+=1
        Y=rng.sample(range(M),rng.randrange(1,M+1))
        assert (solve(Y,k,M) is not None)==brute(Y,k,M),(Y,k,M)
        checks+=1
    print(f"all {checks} exhaustive/random differential cases passed")
