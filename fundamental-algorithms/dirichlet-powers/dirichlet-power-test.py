"""Small exact checks of p-adic/Frobenius compression of Dirichlet powers.
The algorithm in the proof uses the counting engine, not these O(N log N)
arrays. This script tests the algebraic identity and the chain's coefficient
bijection against an independent direct modular power/inverse implementation.
"""
import random
from math import gcd, comb
from collections import Counter

def unit(N): return [0,1]+[0]*(N-1)
def conv(f,g,m):
    N=len(f)-1
    h=[0]*(N+1)
    for i in range(1,N+1):
        if f[i]:
            for j in range(1,N//i+1):
                h[i*j]=(h[i*j]+f[i]*g[j])%m
    return h

def inv(f,m):
    N=len(f)-1
    assert f[1]%m==1
    g=unit(N)
    # triangular equation f*g=delta, independently from compressed periodicity.
    for n in range(2,N+1):
        g[n]=-sum(f[d]*g[n//d] for d in range(2,n+1) if n%d==0)%m
    assert conv(f,g,m)==unit(N)
    return g

def power(f,k,m):
    if k<0: return power(inv(f,m),-k,m)
    h=unit(len(f)-1)
    while k:
        if k&1: h=conv(h,f,m)
        k>>=1
        if k: f=conv(f,f,m)
    return h

def push(f,e):
    N=len(f)-1
    h=[0]*(N+1)
    for n in range(1,N+1):
        q=n**e
        if q>N: break
        h[q]=f[n]
    return h

def digit_plan(N,k,p,a):
    b=N.bit_length()
    J=0
    while p**(J+1)<=b: J+=1
    r=k%p**(J+a)
    c=[r%p**a]+[p**(a-1)*(r//p**(l+a-1)%p) for l in range(1,J+1)]
    assert sum(c[l]*p**l for l in range(J+1))==r
    return c,r

def chain(f,k,p,a):
    N=len(f)-1;m=p**a
    c,r=digit_plan(N,k,p,a)
    h=unit(N)
    # Each iteration is the actual chain x_l = prod factors * x_{l+1}**p.
    for cl in reversed(c):
        h=conv(power(f,cl,m),push(h,p),m)
    return h

def generalized_binom(k,e):
    z=1
    for i in range(1,e+1):
        z=z*(k+i-1)//i
    return z

def dk_at(n,k):
    z=1
    d=2
    while d<=n:
        e=0
        while n%d==0: n//=d;e+=1
        if e: z*=generalized_binom(k,e)
        d+=1
    return z

def factor_families(N,rng):
    return {
        'one':[0]+[1]*N,
        'tau':[0]+[sum(n%d==0 for d in range(1,n+1)) for n in range(1,N+1)],
        'sigma':[0]+[sum(d for d in range(1,n+1) if n%d==0) for n in range(1,N+1)],
        'phi':[0]+[sum(gcd(u,n)==1 for u in range(1,n+1)) for n in range(1,N+1)],
        'random':[0,1]+[rng.randint(-50,100) for n in range(2,N+1)]
    }

def main():
    rng=random.Random(61231)
    checks=Counter(); interval_checks=0; total_coeff=0
    for N in [1,2,3,4,8,15,16,31,32,60,127]:
        for p in [2,3,5,7]:
            for a in [1,2,3,4]:
                m=p**a
                ks=[0,1,2,3,p**a-1,p**a,p**a+1,-1,-2,-p**a,
                    rng.randrange(-10**8,10**8),
                    rng.getrandbits(128),-rng.getrandbits(128)]
                for name,f in factor_families(N,rng).items():
                    for k in ks:
                        expected=power(f,k,m)
                        got=chain(f,k,p,a)
                        assert expected==got,(N,p,a,name,k)
                        checks[name]+=1;total_coeff+=N
                        if name=='one':
                            assert got==[0]+[dk_at(n,k)%m for n in range(1,N+1)]
                            checks['independent binomial']+=1
                        l=rng.randrange(1,N+1);r=rng.randrange(l,N+1)
                        assert sum(got[l:r+1])%m==sum(expected[l:r+1])%m
                        interval_checks+=1
    print('checks',dict(checks),'full coefficient positions',total_coeff,'interval checks',interval_checks)
    print('All checks passed. No claim of an implementation of the counting engine.')
if __name__=='__main__': main()
