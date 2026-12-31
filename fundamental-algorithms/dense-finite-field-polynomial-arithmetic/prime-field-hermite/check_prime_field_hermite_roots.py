"""Exact small tests for complete-field Hermite transforms and long prime-field root products."""
import math,random
rng=random.Random(20261231)

def conv(a,b,p):
    c=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):c[i+j]=(c[i+j]+x*y)%p
    return c
def cyc(a,b,p):
    q=len(a);c=conv(a,b,p);return [(c[i]+(c[i+q] if i+q<len(c) else 0))%p for i in range(q)]
def pad(a,n):return a[:n]+[0]*max(0,n-len(a))
def trim(a):
    while len(a)>1 and not a[-1]:a.pop()
    return a
def fact(p):
    f=[1]*p
    for i in range(1,p):f[i]=f[i-1]*i%p
    return f,[pow(x,-1,p) for x in f]
def rev_pascal(a,p,sgn):
    h=len(a);F,I=fact(p)
    u=[a[i]*F[i]%p for i in range(h)][::-1]
    b=[pow(sgn,j,p)*I[j]%p for j in range(h)]
    v=conv(u,b,p)
    return [I[i]*v[h-1-i]%p for i in range(h)]
def to_base(q,h,f):
    f=pad(f,q*h);B=[[0]*q for _ in range(h)]
    for s in range(q+h-1):
        a=[f[q*u+s-u] if 0<=s-u<q else 0 for u in range(h)]
        for t,b in enumerate(rev_pascal(a,q,1)):
            if not b:continue
            d=s-t;assert d>=0
            if d<q:B[t][d]=(B[t][d]+b)%q
            else:
                assert t+1<h and d-q+1<q
                B[t+1][d-q]=(B[t+1][d-q]+b)%q
                B[t][d-q+1]=(B[t][d-q+1]+b)%q
    return B
def from_base(q,h,B):
    c=[0]*(q*h)
    for s in range(q+h-1):
        a=[B[t][s-t] if 0<=s-t<q else 0 for t in range(h)]
        for u,v in enumerate(rev_pascal(a,q,-1)):
            if not v:continue
            i=q*u+s-u;assert 0<=i<len(c)
            c[i]=(c[i]+v)%q
    return c
def shift(q,h,A,sgn):
    F,I=fact(q);B=[[0]*q for _ in range(h)]
    for s in range(q+h-1):
        lo=max(0,s-q+1);hi=min(h-1,s)
        a=[A[t][s-t]*F[s-t]%q for t in range(lo,hi+1)]
        b=[pow(sgn,j,q)*I[j]%q for j in range(hi-lo+1)]
        c=conv(a,b,q)
        for r in range(lo,hi+1):B[r][s-r]=c[r-lo]*I[s-r]%q
    return B
def tables(p):
    for g in range(1,p):
        E=[pow(g,j,p) for j in range(p-1)]
        if len(set(E))==p-1:
            L=[None]*p
            for j,x in enumerate(E):L[x]=j
            return g,E,L
def full_eval(q,a):
    g,E,L=tables(q);a=pad(a,q);v=a[:-1];v[0]=(v[0]+a[-1])%q
    y=[a[0]]+[0]*(q-1)
    for i,x in enumerate(E):y[x]=sum(v[j]*pow(g,i*j,q) for j in range(q-1))%q
    return y
def full_interp(q,y):
    g,E,L=tables(q);v=[-sum(y[x]*pow(g,-i*j,q) for j,x in enumerate(E))%q for i in range(q-1)]
    return [y[0]]+v[1:]+[(v[0]-y[0])%q]
def hermite_eval(q,h,f):
    B=to_base(q,h,f)
    G=[[pow(-1,t,q)*u%q for u in row] for t,row in enumerate(B)]
    H=shift(q,h,G,1)
    V=[full_eval(q,row) for row in H]
    return [[V[t][x] for t in range(h)] for x in range(q)]
def hermite_interp(q,h,Y):
    H=[full_interp(q,[Y[x][t] for x in range(q)]) for t in range(h)]
    G=shift(q,h,H,-1)
    B=[[pow(-1,t,q)*u%q for u in row] for t,row in enumerate(G)]
    return from_base(q,h,B)
def direct_jets(q,h,f):
    return [[sum(a*math.comb(i,j)*pow(x,i-j,q) for i,a in enumerate(f) if i>=j)%q for j in range(h)] for x in range(q)]
def exp_series(q,h,a):
    b=[1]
    for k in range(1,h):b.append(sum(j*a[j]*b[k-j] for j in range(1,k+1))*pow(k,-1,q)%q)
    return b
def vp(q,h):
    a=[0]*(q*h+1)
    for u in range(h+1):a[q*u+h-u]=math.comb(h,u)*pow(-1,h-u,q)%q
    return a
def product_jet(q,roots):
    n=len(roots)
    if n==0:return [1]
    assert n<=q*q
    h=(n+q-1)//q
    A=[0]*q
    for x in roots:A[x]+=1
    g,E,L=tables(q)
    W=cyc([a%(q-1) for a in A],[0]+L[1:],q-1)
    W=[E[u%(q-1)] for u in W]
    logseries=[[0]*h for _ in range(q)]
    v=[0]+[1]*(q-1);inv=[0]+[pow(x,-1,q) for x in range(1,q)]
    for j in range(1,h):
        v=[u*z%q for u,z in zip(v,inv)]
        z=cyc([a%q for a in A],v,q)
        for a,r in enumerate(z):logseries[a][j]=r*pow(j,-1,q)*pow(-1,j+1,q)%q
    Y=[]
    for a in range(q):
        e=A[a]
        if e>=h:Y.append([0]*h)
        else:
            E0=exp_series(q,h,logseries[a])
            Y.append([0]*e+[W[a]*u%q for u in E0[:h-e]])
    P=hermite_interp(q,h,Y)
    if n==q*h:P=[(a+b)%q for a,b in zip(P+[0],vp(q,h))]
    return P[:n+1]
def naive_product(q,roots):
    a=[1]
    for x in roots:a=conv(a,[-x%q,1],q)
    return a
def binary_product(q,roots):
    A=[0]*q
    for a in roots:A[a]+=1
    tr=max(1,q//q.bit_length());z=[1]
    for j in reversed(range(max(A).bit_length())):
        s=[a for a,x in enumerate(A) if (x>>j)&1]
        b=product_jet(q,s) if len(s)>=tr else naive_product(q,s)
        z=conv(conv(z,z,q),b,q)
    return z
def divexact(q,a,b):
    a=trim(a[:]);n=len(a);m=len(b)
    if n<m:
        assert not any(a);return [0]
    out=[0]*(n-m+1)
    for i in range(n-1,m-2,-1):
        r=a[i];out[i-m+1]=r
        for j,z in enumerate(b):a[i-m+1+j]=(a[i-m+1+j]-r*z)%q
    assert not any(a)
    return out
checks=[0]*5
for q in [2,3,5,7,11]:
    for h in sorted(set([1,2,q,max(1,q-1),rng.randrange(1,q+1)])):
        if h>q:continue
        for _ in range(5):
            f=[rng.randrange(q) for _ in range(q*h)]
            assert from_base(q,h,to_base(q,h,f))==f
            checks[0]+=1
            Y=hermite_eval(q,h,f)
            assert Y==direct_jets(q,h,f) and hermite_interp(q,h,Y)==f
            checks[1]+=1
        for _ in range(3):
            m=[rng.randrange(h+1) for a in range(q)]
            n=sum(m)
            if not n:continue
            f=[rng.randrange(q) for _ in range(n)]
            Q=product_jet(q,[a for a,v in enumerate(m) for _ in range(h-v)])
            Y=hermite_eval(q,h,f);Z=hermite_eval(q,h,Q)
            H=hermite_interp(q,h,[pad(conv(y[:t],z,q),h) if t else [0]*h for y,z,t in zip(Y,Z,m)])
            assert pad(divexact(q,H,Q),n)==f
            checks[2]+=1
    cases=[[],[0],[0]*q,[1]*(q*q),[0]*(q*q-1),list(range(q))*q,list(range(q))*(q-1),[q-1]*(q+1)]
    cases+=[[rng.randrange(q) for _ in range(rng.randrange(1,q*q+1))] for _ in range(12)]
    for roots in cases:
        assert product_jet(q,roots)==naive_product(q,roots)
        checks[3]+=1
    for _ in range(4):
        roots=[rng.randrange(q) for _ in range(rng.randrange(q*q+1,2*q*q+12))]
        assert binary_product(q,roots)==naive_product(q,roots)
        checks[4]+=1
for title,z in zip(["L-power coordinate round trips","complete Hermite evaluation/interpolation","variable Hermite complement interpolation","root products incl high multiplicities and degree q²","n>q² binary layers"],checks):
    print(title+":",z)
print("PASS: exact small-instance Hermite and root-product identities; no asymptotic timing")
