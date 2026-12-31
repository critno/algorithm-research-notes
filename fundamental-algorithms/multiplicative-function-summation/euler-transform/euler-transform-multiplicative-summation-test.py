#!/usr/bin/env python3
"""Finite algebra/combination tests; no external Ni/Anthropic engine is implemented."""
from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd, isqrt, prod
from random import Random

RNG=Random(2612311337)
ST=Counter()
def trim(p):
    p=list(p)
    while p and not p[-1]: p.pop()
    return p or [0]
def add(a,b,scale=1):
    c=[0]*max(len(a),len(b))
    for i,x in enumerate(a): c[i]+=x
    for i,x in enumerate(b): c[i]+=scale*x
    return trim(c)
def mul(a,b):
    c=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b): c[i+j]+=x*y
    return trim(c)
def subst(a,k):
    r=[0]*((len(a)-1)*k+1)
    for i,v in enumerate(a):r[i*k]=v
    return r
def ev(a,x):
    r=0
    for v in a[::-1]:r=r*x+v
    return r
def factors(n):
    res=[];p=2
    while p*p<=n:
        if n%p==0:
            e=0
            while n%p==0:n//=p;e+=1
            res.append((p,e))
        p+=1
    if n>1:res.append((n,1))
    return res
def mu(n):
    f=factors(n)
    return 0 if any(e>1 for _,e in f) else (-1)**len(f)
def cb(alpha,v):
    x=1
    for i in range(1,v+1):
        y=x*(alpha+i-1)
        assert y%i==0
        x=y//i
    return x
def transform(P):
    b=len(P)-1
    G=[[0] for _ in P]
    for n in range(1,b+1):
        v=[n*c for c in P[n]]
        for k in range(1,n):
            v=add(v,mul(G[k],P[n-k]),-1)
        G[n]=v
    ans={}
    for n in range(1,b+1):
        v=[0]
        for k in range(1,n+1):
            if n%k==0:
                v=add(v,subst(G[n//k],k),mu(k))
        assert all(c%n==0 for c in v)
        tot=0
        for j,c in enumerate(v):
            if c:
                ans[n,j]=c//n
                tot+=abs(c//n)
        ST["adams_mobius_coeffs"]+=len(v)
        ST["negative_euler_exponents"]+=sum(c<0 for c in v)
    return ans
def reconstruct(alpha,b):
    P=[[1]]+[[0] for _ in range(b)]
    for (d,j),a in sorted(alpha.items()):
        Q=[[0] for _ in range(b+1)]
        for e in range(b+1):
            if P[e]==[0]:continue
            for v in range((b-e)//d+1):
                c=cb(a,v)
                if c:
                    Q[e+d*v]=add(Q[e+d*v],[0]*(j*v)+[c*x for x in P[e]])
                    ST["formal_factor_terms"]+=1
        P=Q
    return P
def dirichlet_conv(A,B,N):
    out=[0]*(N+1)
    for x in range(1,N+1):
        if not A[x]: continue
        for y in range(1,N//x+1):
            if B[y]: out[x*y]+=A[x]*B[y]
    return out
def one_factor(d,j,a,N):
    out=[0]*(N+1)
    for x in range(1,N+1):
        if x**d>N:break
        v=x**j
        for _,e in factors(x):v*=cb(a,e)
        out[x**d]=v
        ST["generalized_binomial_factor_points"]+=1
    return out
def direct(P,N):
    vals=[0]+[1]*N
    for n in range(2,N+1):
        for p,e in factors(n): vals[n]*=ev(P[e],p)
    return vals
def dense_ring_test(P,alpha,N):
    out=[0,1]+[0]*(N-1)
    for (d,j),a in alpha.items():
        out=dirichlet_conv(out,one_factor(d,j,a,N),N)
    assert out==direct(P,N)
    ST["dirichlet_full_tables"]+=1
    ST["direct_coefficients"]+=N
    return out

def high_enumeration(alpha,N,D,lo):
    types=[(d,j,a) for (d,j),a in sorted(alpha.items()) if d>=D]
    b=N.bit_length()
    total=0
    def profiles(i,rem,prof):
        nonlocal total
        if i==len(types):
            ST["high_profiles"]+=1
            active=[(dj,h) for dj,h in zip(types,prof) if h]
            for xs in product(*(range(1<<h,1<<(h+1)) for _,h in active)):
                q=1;w=1
                ST["high_raw_tuples"]+=1
                for (d,j,a),x in zip((dj for dj,h in active),xs):
                    q*=x**d
                    v=x**j
                    for _,e in factors(x):v*=cb(a,e)
                    w*=v
                if q<=N:
                    ST["high_feasible_tuples"]+=1
                    total+=w*lo[N//q]
            return
        maxh=rem//types[i][0]
        for h in range(maxh+1):
            profiles(i+1,rem-types[i][0]*h,prof+[h])
    profiles(0,b,[])
    return total

def labelled_low(alpha,N,D,brute_profiles=False):
    out=[0,1]+[0]*(N-1)
    slots=[]
    for (d,j),a in alpha.items():
        if d>=D:continue
        for k in range(abs(a)):
            slots.append((d,j,1 if a>0 else -1))
            out=dirichlet_conv(out,one_factor(d,j,1 if a>0 else -1,N),N)
            ST["labelled_low_slots"]+=1
    pref=[0]*(N+1)
    for n in range(1,N+1):pref[n]=pref[n-1]+out[n]
    if brute_profiles and len(slots)<=6:
        # Actual labelled h profiles, exact weights/product indices.
        b=N.bit_length()
        check=[0]*(N+1)
        def rec(i,rem,prof):
            if i==len(slots):
                for xs in product(*(range(1<<h,1<<(h+1)) if h else [1] for h in prof)):
                    q=1;v=1
                    for (d,j,sign),x in zip(slots,xs):
                        q*=x**d
                        v*=x**j*(mu(x) if sign<0 else 1)
                    if q<=N:
                        check[q]+=v
                        ST["low_feasible_labelled_tuples"]+=1
                ST["low_profiles"]+=1
                return
            d=slots[i][0]
            for h in range(rem//d+1): rec(i+1,rem-d*h,prof+[h])
        rec(0,b,[])
        assert check==out
        ST["low_profile_table_matches"]+=1
    return pref

# Generate arbitrary signed P, verify Euler transform polynomial identity and Dirichlet result.
for i in range(90):
    N=RNG.randrange(10,130)
    b=N.bit_length()
    P=[[1]]
    for e in range(1,b+1):
        deg=RNG.randint(0,min(e*e,5))
        P.append(trim([RNG.randint(-2,2) for _ in range(deg+1)]))
    a=transform(P)
    assert reconstruct(a,b)==P
    ST["arbitrary_signed_polynomial_instances"]+=1
    out=dense_ring_test(P,a,N)
    if i<45:
        D=2
        lo=labelled_low(a,N,D,True)
        assert high_enumeration(a,N,D,lo)==sum(out)
        ST["full_high_low_matches"]+=1

# Explicit Euler input includes weighted/negative and eventually nonnegative subclass.
for i in range(75):
    N=RNG.randrange(12,230);b=N.bit_length()
    a={}
    for t in range(RNG.randint(1,8)):
        d=RNG.randint(1,b)
        j=RNG.randint(0,2*d)
        a[d,j]=RNG.randint(-3,3)
    a={k:v for k,v in a.items() if v}
    P=reconstruct(a,b)
    assert transform(P)==a
    out=dense_ring_test(P,a,N)
    D=RNG.randint(2,min(4,b))
    lo=labelled_low(a,N,D,True)
    assert high_enumeration(a,N,D,lo)==sum(out)
    ST["full_high_low_matches"]+=1
    ST["explicit_euler_instances"]+=1

# Named examples, both signed and positive.
for z in [1,2,3,4,7]:
    N=150;b=N.bit_length()
    P=[[z**e] for e in range(b+1)]
    a=transform(P)
    assert all(j==0 and x>=0 for (d,j),x in a.items())
    out=dense_ring_test(P,a,N)
    for D in [2,3]:
        lo=labelled_low(a,N,D,True)
        assert high_enumeration(a,N,D,lo)==sum(out)
    ST["necklace_omega_instances"]+=1
for name in ["mu","phi","divisor","sigma","2omega","squarefree","zero"]:
    N=250;b=N.bit_length();P=[[1]]
    for e in range(1,b+1):
        if name=="mu": p=[-1] if e==1 else [0]
        elif name=="phi": p=[0]*(e-1)+[-1,1]
        elif name=="divisor":p=[e+1]
        elif name=="sigma":p=[1]*(e+1)
        elif name=="2omega":p=[2]
        elif name=="squarefree":p=[int(e==1)]
        elif name=="zero":p=[0]
        P.append(p)
    a=transform(P);out=dense_ring_test(P,a,N)
    D=3;lo=labelled_low(a,N,D,True)
    assert high_enumeration(a,N,D,lo)==sum(out)
    ST["named_function_instances"]+=1

# Multi-exponent product by actual prefix-free gamma trie and binary Horner.
def code(d):
    s=bin(d)[2:];return '0'*(len(s)-1)+s
def gamma_product(points,depth=0):
    if not points:return 1,0,0
    if len(points)==1:return points[0][1],points[0][2],0
    L,R=[],[]
    for d,x,w in points:
        s=code(d)
        assert depth<len(s)
        (L if s[depth]=='0' else R).append((d,x,w))
    if not L or not R:return gamma_product(points,depth+1)
    a,u,c=gamma_product(L,depth+1);b,v,e=gamma_product(R,depth+1)
    assert a*b<1<<(u+v)
    ST["gamma_branch_multiplies"]+=1
    return a*b,u+v,c+e+u+v
for it in range(1000):
    ds=RNG.sample(range(1,260),RNG.randint(1,35))
    points=[(d,RNG.randrange(1,17),RNG.randint(5,12)) for d in ds]
    W=sum(d*w for d,x,w in points)
    ys=[];bill=0
    for ell in range(max(ds).bit_length()):
        ps=[(d,x,w) for d,x,w in points if d>>ell&1]
        y,V,charge=gamma_product(ps)
        assert y==prod(x for _,x,_ in ps)
        assert V==sum(w for _,_,w in ps)
        bill+=charge
        ys.append((y,V))
    # Explicit quantitative bound: (2 floor(log d)+1)*(log d+1) <= 12d.
    assert bill<=12*W
    Z,U=1,0;hornerbill=0
    for y,V in ys[::-1]:
        Z=y*Z*Z
        U=V+2*U
        assert Z<=1<<U
        hornerbill+=U
    assert hornerbill<=2*W and Z==prod(x**d for d,x,w in points)
    ST["gamma_horner_cases"]+=1
    ST["gamma_width_sum"]+=bill
    ST["gamma_weighted_width_budget"]+=W

# Direct Farey rank witness uniqueness and dyadic select. Test actual selection with brute oracle.
for N in range(2,35):
    F=sorted({Fraction(a,b) for b in range(1,N+1) for a in range(b+1)})
    for den in range(2,N+1):
        for a in range(1,den):
            inv=[(u,(a*u-1)//den) for u in range(1,den) if (a*u-1)%den==0 and 0<=(a*u-1)//den<a]
            assert len(inv)==int(gcd(a,den)==1)
            ST["farey_inverse_witness_cases"]+=1
    scale=1<<(2*N.bit_length()+2)
    for k in [1,*[RNG.randint(2,len(F)) for _ in range(20)]]:
        if k==1:assert F[0]==0;continue
        lo,hi=0,scale
        while hi-lo>1:
            m=(lo+hi)//2
            if sum(v<=Fraction(m,scale) for v in F)>=k:hi=m
            else:lo=m
        one=[v for v in F if Fraction(lo,scale)<v<=Fraction(hi,scale)]
        assert one==[F[k-1]]
        ST["farey_dyadic_select_cases"]+=1

print("PASS: exact finite algebra, high/low enumeration, labelled profiles, width and Farey tests")
for key,value in sorted(ST.items()): print(f"{key}: {value:,}")
