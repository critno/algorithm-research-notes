#!/usr/bin/env python3
"""Finite mechanism tests. The exact weighted prime queries use brute-force primes here,
not the external Ni/Anthropic counting engine."""
from collections import Counter, defaultdict
from math import gcd, isqrt, lcm, prod, factorial
from random import Random

stats = Counter()
rng = Random(198606)
def primes_upto(n):
    sieve = bytearray(b'\x01')*(n+1)
    sieve[:min(n+1,2)] = b'\x00'*min(n+1,2)
    for p in range(2,isqrt(n)+1):
        if sieve[p]:
            sieve[p*p:n+1:p] = b'\x00'*((n-p*p)//p+1)
    return [p for p in range(2,n+1) if sieve[p]]

def valuation(n,p):
    ans=0
    while n and n%p==0:
        n//=p
        ans+=1
    return ans

def choose_d(n,p,a):
    L=n.bit_length()+pow(p,a).bit_length()+8
    # ceil(sqrt(log2 L)) is min D with L<=2^(D^2).
    D=1
    while L>1<<(D*D):
        D+=1
    k=max(1,(a+D)//(D+1))
    d=(a-1)//k
    assert d<=D
    return k,d

def pow_constraints(t,j,Q):
    """Tests unique modular quotient constraints used in count network."""
    h,t0=divmod(t,Q)
    assert t==Q*h+t0 and 0<=t0<Q
    z=1
    for bit in bin(j)[2:]:
        h,z2=divmod(z*z,Q)
        assert 0<=h<Q and 0<=z2<Q and z*z==Q*h+z2
        stats["unique_mul_divmod_steps"]+=1
        z=z2
        if bit=="1":
            h,z2=divmod(z*t0,Q)
            assert 0<=h<Q and 0<=z2<Q and z*t0==Q*h+z2
            stats["unique_mul_divmod_steps"]+=1
            z=z2
    assert z==pow(t,j,Q)
    return z

def newton(tlist,p,a,k,verify=True):
    d=(a-1)//k
    vp=valuation(factorial(d),p)
    Q=pow(p,a+vp)
    S=[None]+[sum(pow_constraints(t,j,Q) for t in tlist)%Q
              for j in range(1,d+1)]
    for j in range(1,d+1):
        assert S[j] == sum(pow(t,j) for t in tlist)%Q
        stats["weighted_moments"]+=1
    e=[1]
    Qprev=Q
    if verify:
        E=[1]+[0]*d
        for t in tlist:
            for j in range(d,0,-1):
                E[j]+=t*E[j-1]
    for j in range(1,d+1):
        h=valuation(j,p)
        Qj=Qprev//pow(p,h)
        R=sum((-1)**(i-1)*e[j-i]*S[i] for i in range(1,j+1))%Qprev
        assert R%pow(p,h)==0
        u=j//pow(p,h)
        ej=(R//pow(p,h))*pow(u,-1,Qj)%Qj
        if verify:
            assert ej==E[j]%Qj
        e.append(ej)
        Qprev=Qj
        stats["newton_steps"]+=1
        stats["nonunit_divisions"]+=h>0
    assert Qprev==pow(p,a)
    return e

def grouped_unit(n,p,a,ps=None,force_k=None):
    M=pow(p,a)
    k,d=choose_d(n,p,a) if force_k is None else (force_k,(a-1)//force_k)
    B=pow(p,k)
    if ps is None: ps=primes_upto(n)
    bins=defaultdict(list)
    seen=set()
    for q in ps:
        if q>n or q==p: continue
        t,r=divmod(q,B)
        assert 1<=r<B and r%p!=0
        assert r+B*t==q and q not in seen
        bins[r].append(t)
        seen.add(q)
    # The actual asymptotic count algorithm enumerates B bins; tests skip empty bins
    # to let very-high-precision test moduli exercise the same product logic quickly.
    ans=1
    for r,tlist in bins.items():
        C=len(tlist)
        e=newton(tlist,p,a,k)
        u=B*pow(r,-1,M)%M
        val=pow(r,C,M)*sum(pow(u,j,M)*e[j] for j in range(d+1))%M
        expected=prod(r+B*t for t in tlist)%M
        assert val==expected
        ans=ans*val%M
        stats["nonempty_bins"]+=1
        stats["primes_represented"]+=C
        stats["zero_t_members"]+=sum(t==0 for t in tlist)
    expected=prod(q for q in ps if q<=n and q!=p)%M
    assert ans==expected
    stats["primorial_unit_cases"]+=1
    stats["one_bin_d_zero"]+=d==0
    return ans

def iroot(n,j):
    lo,hi=0,n+1
    while hi-lo>1:
        m=(hi+lo)//2
        if m**j<=n: lo=m
        else: hi=m
    assert lo**j<=n<(lo+1)**j
    return lo

def group_lcm(n,p,a,ps):
    M=pow(p,a)
    e=0
    while p**(e+1)<=n:e+=1
    ans=1
    for j in range(1,n.bit_length()):
        m=iroot(n,j)
        ans=ans*grouped_unit(m,p,a,ps)%M
        stats["integer_roots"]+=1
    C=1
    for i in range(1,n+1):
        C=lcm(C,i)
    assert C%p**e==0 and (C//p**e)%p!=0
    assert ans==(C//p**e)%M
    assert ans*pow(p,e,M)%M==C%M
    stats["lcm_cases"]+=1
    return ans*pow(p,e,M)%M

def crt(aa,mm):
    M=prod(mm)
    return sum(a*(M//m)*pow(M//m,-1,m) for a,m in zip(aa,mm))%M

# Repeated values, zeros, high precision, and long d arbitrary test Newton alone.
for p in (2,3,5,7,11,97):
    cases=[]
    for i in range(80):
        a=rng.randint(1,65)
        k=rng.randint(max(1,a//16),a)
        tlist=[rng.choice([0,1,3,rng.getrandbits(64)]) for _ in range(rng.randrange(0,24))]
        cases.append((a,k,tlist))
    cases += [(25,1,[0,1,1,2,2]*3),(10,1,[]),(9,2,[0,0,0])]
    for a,k,tlist in cases:
        es=newton(tlist,p,a,k)
        assert len(es)==(a-1)//k+1
        stats["independent_newton_cases"]+=1

# Full primorial, with p<=N or p>N, and both normal and aggressive precision choice.
ps=primes_upto(5000)
for n in list(range(2,73))+[100,251,499,1000,2000,5000]:
    for p,a in [(2,1),(2,2),(2,7),(2,19),(2,51),(3,3),(3,18),(5,13),(7,6),(23,2),(101,5)]:
        M=p**a
        A=grouped_unit(n,p,a,ps)
        assert A*(p if p<=n else 1)%M==prod(q for q in ps if q<=n)%M
        stats["full_primorial_cases"]+=1
for i in range(64):
    n=rng.randrange(2,385); p=rng.choice([2,3,5,7,17,101]); a=rng.randint(2,26)
    grouped_unit(n,p,a,ps,force_k=1)
    stats["nondefault_k_cases"]+=1

# Different prime power components and exact integer-root LCM.
for n in list(range(2,38))+[64,89,128,251,500]:
    for p,a in [(2,8),(2,32),(3,9),(5,4),(11,3)]:
        group_lcm(n,p,a,ps)
for n in [*range(2,34),97,211]:
    factors=[(2,11),(3,7),(7,4)]
    mods=[p**a for p,a in factors]
    P0=prod(q for q in ps if q<=n)
    rem=[grouped_unit(n,p,a,ps)*(p if p<=n else 1)%M
         for (p,a),M in zip(factors,mods)]
    assert crt(rem,mods)==P0%prod(mods)
    rem2=[group_lcm(n,p,a,ps) for p,a in factors]
    assert crt(rem2,mods)==lcm(*range(1,n+1))%prod(mods)
    stats["crt_cases"]+=2
print("PASS: all finite mechanism checks, exact integer arithmetic")
for k,v in sorted(stats.items()):
    print(f"{k}: {v:,}")
