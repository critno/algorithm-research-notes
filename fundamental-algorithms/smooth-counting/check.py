"""Deterministic small-domain tests of the exact combinatorial algorithms.
Not a test of Ni's count engine, the external analytic tables, or fast FPS runtime.
"""
from bisect import bisect_left, bisect_right
from collections import Counter
from itertools import combinations
from math import isqrt, prod
import random

def ceildiv(a,b): return (a+b-1)//b
def ceilroot(n):
    k=isqrt(n)
    return k+(k*k<n)

def spf_table(n):
    spf=list(range(n+1))
    for p in range(2,isqrt(n)+1):
        if spf[p]==p:
            for k in range(p*p,n+1,p):
                if spf[k]==k: spf[k]=p
    return spf

def fact(n,spf):
    while n>1:
        p=spf[n]
        yield p
        n//=p

def lpf_table(spf):
    lpf=[1]*len(spf)
    for n in range(2,len(spf)):
        lpf[n]=max(spf[n],lpf[n//spf[n]])
    return lpf

def enum_smooth(s,y,primes):
    out=[]
    k=bisect_right(primes,y)
    def dfs(n,j,lo,hi):
        out.append((n,lo,hi))
        for i in range(j,k):
            p=primes[i]
            if p>s//n: break
            dfs(n*p,i,lo or p,p)
    dfs(1,0,0,1)
    return out

def canonical(N,y,primes,spf,lpf,test_pairs=False):
    if y<2: return 1,0,0
    if y>=N: return N,0,0
    S=ceilroot(N*y)
    A=enum_smooth(S,y,primes)
    exact=[n for n in range(1,S+1) if lpf[n]<=y]
    assert sorted(n for n,_,_ in A)==exact
    assert all((n==1 or lo==spf[n]) and hi==lpf[n] for n,lo,hi in A)
    nums=exact
    coords={n:j for j,n in enumerate(nums,1)}
    bit=[0]*(len(nums)+1)
    def add(i):
        while i<len(bit):
            bit[i]+=1
            i+=i & -i
    def cnt(i):
        result=0
        while i:
            result+=bit[i]
            i-=i & -i
        return result
    by_max=sorted(A,key=lambda rec:rec[2])
    queries=sorted((r for r in A if r[0]>1), key=lambda rec:rec[1])
    i=0
    total=len(A)
    duplicate_boundary=0
    recovered=set()
    for v,p,_ in queries:
        while i<len(by_max) and by_max[i][2]<=p:
            add(coords[by_max[i][0]])
            i+=1
        l,r=S//p+1,min(S,N//v)
        c=cnt(bisect_right(nums,r))-cnt(bisect_left(nums,l)) if l<=r else 0
        total+=c
        if test_pairs:
            pairs=[(u,u*v) for u,_,hi in A if hi<=p and l<=u<=r]
            assert len(pairs)==c
            for u,n in pairs:
                assert n not in recovered
                recovered.add(n)
                fs=list(fact(n,spf))
                seen=1
                for f in fs:
                    if seen*f>S:
                        assert f==p and seen==u
                        break
                    seen*=f
                else: raise AssertionError("split did not exceed S")
                duplicate_boundary+=(u>1 and lpf[u]==p)
    if test_pairs:
        assert recovered=={n for n in range(S+1,N+1) if lpf[n]<=y}
    return total,len(A),duplicate_boundary

def bucket(N,y,K):
    # For small tests, use any K>=2 and an exact rational upper bound
    # U=floor(beta^(J+2*floor(J/w_min))); this replaces the asymptotic
    # simplified U in the proof (large K is not assumed for these tests).
    if y<2: return 1,0,0,0
    if y>=N: return N,0,0,0
    Q=K*K
    T=[Q]
    while T[-1]<=Q*N:
        T.append(ceildiv(T[-1]*(K+1),K))
    J=len(T)-1
    for j,t in enumerate(T):
        assert (K+1)**j*Q<=K**j*t
        assert K**(j+1)*t < (K+1)**(j+1)*Q
    C=[ceildiv(t,Q) for t in T]
    def w(p):
        assert 2<=p<=N
        j=bisect_right(T,Q*p)-1
        assert 0<j<J
        assert (K+1)**j<=p*K**j
        assert p*K**(j+2)<(K+1)**(j+2)
        return j
    E=J+2*(J//w(2))
    U=(K+1)**E//K**E
    assert U>=N
    spf=spf_table(max(U,4*(J+1)))
    primes=[p for p in range(2,len(spf)) if spf[p]==p]
    pi=lambda v: bisect_right(primes,v)
    cs=[0]*J
    for j in range(J):
        a=max(2,C[j])
        d=min(y,C[j+1]-1)
        cs[j]=pi(d)-pi(a-1) if a<=d else 0
    assert cs[0]==0
    brute_counts=Counter(w(p) for p in primes if p<=y)
    assert dict((j,c) for j,c in enumerate(cs) if c)==dict(brute_counts)

    # Integer Euler product by unbounded knapsack, used only as independent
    # small-case coefficient reference.
    ref=[1]+[0]*J
    for p in primes:
        if p>y: break
        v=w(p)
        for d in range(v,J+1): ref[d]+=ref[d-v]
    # Field test of the exact F'=F * (log F)' recurrence, with the same
    # harmonic coefficient generation as the fast algorithm (not fast exp).
    qs=[]
    for a,d in [(J+1,2*(J+1)),(2*(J+1),4*(J+1))]:
        q=primes[bisect_right(primes,a)]
        assert a<q<d
        qs.append(q)
    ares=[]
    for q in qs:
        coeff=[0]*(J+1)
        for weight,c in enumerate(cs):
            if weight:
                for d in range(weight,J+1,weight):
                    coeff[d]=(coeff[d]+weight*c)%q
        f=[1]+[0]*J
        for d in range(1,J+1):
            f[d]=(sum(coeff[i]*f[d-i] for i in range(1,d+1))*pow(d,-1,q))%q
        assert f==[x%q for x in ref]
        ares.append(sum(f)%q)
    q1,q2=qs
    A=ares[0]+q1*((ares[1]-ares[0])*pow(q1,-1,q2)%q2)
    assert A==sum(ref) and A<q1*q2

    # Independently factor every n in the correction window by segmented
    # division and verify against SPF factorizations.
    rem=list(range(N+1,U+1))
    factors=[[] for _ in rem]
    for p in primes:
        if p>isqrt(U): break
        for n in range(ceildiv(N+1,p)*p,U+1,p):
            i=n-(N+1)
            while rem[i]%p==0:
                rem[i]//=p
                factors[i].append(p)
    extras=0
    for i,(v,fs) in enumerate(zip(rem,factors)):
        n=N+1+i
        if v>1: fs.append(v)
        assert fs==list(fact(n,spf))
        if all(p<=y for p in fs) and sum(w(p) for p in fs)<=J:
            extras+=1
    S=sum(1 for n in range(1,N+1) if all(p<=y for p in fact(n,spf)))
    visited=sum(1 for n in range(1,U+1) if all(p<=y for p in fact(n,spf))
                and sum(w(p) for p in fact(n,spf))<=J)
    assert A==visited
    assert A-extras==S
    return S,J,extras,U-N

def inclusion(N,y,primes,lpf):
    ps=primes[bisect_right(primes,y):bisect_right(primes,N)]
    counts=Counter()
    counts[0]=N
    def visit(j,partial,last):
        for i in range(last,len(ps)):
            p=ps[i]
            if p>N//partial: break
            v=partial*p
            counts[j+1]+=N//v
            visit(j+1,v,i+1)
    visit(0,1,0)
    assert sum((-1)**j*v for j,v in counts.items())==sum(lpf[n]<=y for n in range(1,N+1))
    return len(counts)

def main():
    rng=random.Random(20261231)
    NMAX=7000
    spf=spf_table(NMAX)
    lpf=lpf_table(spf)
    primes=[p for p in range(2,NMAX+1) if spf[p]==p]
    cases=records=dups=0
    for N in range(1,181):
        for y in range(0,N+2):
            ans,m,d=canonical(N,y,primes,spf,lpf,test_pairs=True)
            assert ans==sum(x<=y for x in lpf[1:N+1]) if y>=1 else ans==1
            cases+=1; records+=m; dups+=d
    for _ in range(350):
        N=rng.randint(2,NMAX)
        y=rng.randint(1,N+1)
        ans,m,d=canonical(N,y,primes,spf,lpf)
        assert ans==sum(x<=y for x in lpf[1:N+1])
        cases+=1; records+=m
    print("canonical cases",cases,"records enumerated",records,
          "checked splits with repeated boundary prime",dups)
    bcases=entries=extras=band=0
    for N in list(range(3,60))+[80,101,128,199,251,300,449,511,641,733,901,1000]:
        for y in sorted(set([2,3,N//4,N//2,N-1])):
            if not (2<=y<N): continue
            ans,n,e,h=bucket(N,y,max(2,ceilroot(N)))
            assert ans==sum(x<=y for x in lpf[1:N+1])
            bcases+=1; entries+=n; extras+=e; band+=h
    # Deliberately add lower-resolution cases so real overcount correction
    # is exercised substantially rather than accidentally yielding zero.
    for _ in range(75):
        N=rng.randint(20,400)
        y=rng.randint(2,N-1)
        K=rng.randint(3,12)
        ans,n,e,h=bucket(N,y,K)
        assert ans==sum(x<=y for x in lpf[1:N+1])
        bcases+=1; entries+=n; extras+=e; band+=h
    print("log-bucket cases",bcases,"bucket entries",entries,
          "overcounted integers removed",extras,"segment integers factored",band)
    incases=orders=0
    for N in list(range(2,180))+[300,400,1000,2000]:
        for y in sorted(set([1,2,3,5,N//6,N//3,N//2,N-1])):
            if y<1: continue
            orders+=inclusion(N,y,primes,lpf)
            incases+=1
    print("inclusion-exclusion cases",incases,"nonzero order checks",orders)
    print("PASS: exact combinatorial counts/thresholds/finite-field coefficients/CRT/segmented repairs.")

if __name__=="__main__": main()
