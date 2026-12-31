#!/usr/bin/env python3
"""Exact identity tests, NOT a fast-kernel implementation of the asymptotic theorem."""
import random, math
from collections import Counter
rng=random.Random(20261231)

def digits(x,p,k):
    a=[]
    for _ in range(k): a.append(x%p); x//=p
    return a
def enc(a,p): return sum(x*p**i for i,x in enumerate(a))

class Field:
    def __init__(self,p,low):
        self.p=p; self.k=len(low); self.q=p**self.k; self.h=low
        self.b=math.ceil(self.k/4)
        self.c=math.ceil(self.k/self.b)
        self.sz=[p**min(self.b,self.k-i*self.b) for i in range(self.c)]
        self.strides=[p**(i*self.b) for i in range(self.c)]
        self.addtab=[]; self.multab={}
        if self.k>=8:
            for u in range(self.c):
                b=min(self.b,self.k-u*self.b); P=self.sz[u]
                self.addtab.append([[enc([(a+b)%p for a,b in zip(digits(i,p,b),digits(j,p,b))],p) for j in range(P)] for i in range(P)])
            for i in range(self.c):
                for j in range(self.c):
                    self.multab[i,j]=[[self.naive_mul(a*self.strides[i],b*self.strides[j]) for b in range(self.sz[j])] for a in range(self.sz[i])]
        self.build_logs()
    def chunks(self,x): return [(x//s)%n for s,n in zip(self.strides,self.sz)]
    def naive_add(self,x,y): return enc([(a+b)%self.p for a,b in zip(digits(x,self.p,self.k),digits(y,self.p,self.k))],self.p)
    def naive_mul(self,x,y):
        p=self.p;k=self.k
        a=digits(x,p,k);b=digits(y,p,k);c=[0]*(2*k-1)
        for i,u in enumerate(a):
            for j,v in enumerate(b): c[i+j]=(c[i+j]+u*v)%p
        for i in range(2*k-2,k-1,-1):
            for j,h in enumerate(self.h): c[i-k+j]=(c[i-k+j]-c[i]*h)%p
        return enc(c[:k],p)
    def add(self,x,y):
        if self.k<8: return self.naive_add(x,y)
        return sum(self.addtab[i][a][b]*self.strides[i] for i,(a,b) in enumerate(zip(self.chunks(x),self.chunks(y))))
    def neg(self,x): return enc([(-a)%self.p for a in digits(x,self.p,self.k)],self.p)
    def sub(self,x,y): return self.add(x,self.neg(y))
    def table_mul(self,x,y):
        if self.k<8:return self.naive_mul(x,y)
        z=0
        for i,a in enumerate(self.chunks(x)):
            for j,b in enumerate(self.chunks(y)): z=self.add(z,self.multab[i,j][a][b])
        return z
    def power0(self,x,z):
        a=1
        while z:
            if z&1:a=self.table_mul(a,x)
            x=self.table_mul(x,x);z//=2
        return a
    def build_logs(self):
        M=self.q-1;m=M;pr=[];d=2
        while d*d<=m:
            if m%d==0:
                pr.append(d)
                while m%d==0:m//=d
            d+=1
        if m>1:pr.append(m)
        def order(a):
            e=M
            for p in pr:
                while e%p==0 and self.power0(a,e//p)==1:e//=p
            return e
        H=[1];seen={1};g=1;ptr=1
        while len(H)<M:
            while ptr in seen:ptr+=1
            a=ptr;d=len(H);e=order(a);L=math.lcm(d,e)
            assert L>d
            ng=1
            for p in pr:
                du=eu=1;dd=d;ee=e
                while dd%p==0:du*=p;dd//=p
                while ee%p==0:eu*=p;ee//=p
                x,z,u=(g,d,du) if du>=eu else(a,e,eu)
                if u>1:ng=self.table_mul(ng,self.power0(x,z//u))
            aj=1
            for j in range(1,L//d):
                aj=self.table_mul(aj,a)
                for i in range(d):
                    b=self.table_mul(aj,H[i]);assert b not in seen
                    seen.add(b);H.append(b)
            g=ng;assert order(g)==L
        self.g=g;self.exp=[];self.log=[None]*self.q;a=1
        for j in range(M):
            assert self.log[a] is None
            self.log[a]=j;self.exp.append(a);a=self.table_mul(a,g)
        assert a==1 and len(set(self.exp))==M
    def mul(self,x,y):
        return 0 if not x or not y else self.exp[(self.log[x]+self.log[y])%(self.q-1)]
    def power(self,x,n):
        return 1 if not n else 0 if not x else self.exp[(self.log[x]*n)%(self.q-1)]
    def inv(self,x):
        assert x; return self.power(x,self.q-2)

def pconv(F,a,b):
    c=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b): c[i+j]=F.add(c[i+j],F.mul(x,y))
    return c

def horner(F,a,x):
    v=0
    for y in reversed(a): v=F.add(F.mul(v,x),y)
    return v

def prod_naive(F,roots):
    a=[1]
    for x in roots:a=pconv(F,a,[F.neg(x),1])
    return a

def dft_chirp(F,a,root):
    m=len(a)
    u=[F.mul(x,F.power(root,-j*(j-1)//2)) for j,x in enumerate(a)][::-1]
    v=[F.power(root,j*(j-1)//2) for j in range(2*m-1)]
    z=pconv(F,u,v)
    return [F.mul(z[m-1+i],F.power(root,-i*(i-1)//2)) for i in range(m)]

def all_eval(F,a):
    d=[0]*F.q
    for i,z in enumerate(a):
        j=1+(i-1)%(F.q-1) if i else 0
        d[j]=F.add(d[j],z)
    v=d[:-1];v[0]=F.add(v[0],d[-1]);u=dft_chirp(F,v,F.g)
    out=[0]*F.q;out[0]=d[0]
    for x,y in zip(F.exp,u):out[x]=y
    return out

def all_interp(F,y):
    u=dft_chirp(F,[y[x] for x in F.exp],F.inv(F.g))
    w=[F.neg(x) for x in u] # 1/(q-1) = -1
    return [y[0]]+w[1:]+[F.sub(w[0],y[0])]

def Eprod(p,s,a,b):
    t=[0]*(2*p-3)
    for i,u in enumerate(a):
        for j,v in enumerate(b):t[i+j]=(t[i+j]+u*v)%s
    for i in range(len(t)-1,p-2,-1):
        for j in range(p-1):t[i-(p-1)+j]=(t[i-(p-1)+j]-t[i])%s
    return tuple(t[:p-1])
def Epowers(p,s):
    z=(1,)+(0,)*(p-2);u=(s-1,) if p==2 else (0,1)+(0,)*(p-3)
    a=[z]
    for i in range(1,p):a.append(Eprod(p,s,a[-1],u))
    assert Eprod(p,s,a[-1],u)==z
    return a
def Etensor(p,s,k,a,inverse=False):
    a=a[:];z=Epowers(p,s);q=len(a)
    inv=pow(p,-1,s) if inverse else 1
    for ax in range(k):
        step=p**ax;b=a[:]
        for i in range(q):
            j=(i//step)%p;row=[0]*(p-1);base=i-j*step
            for h in range(p):
                term=Eprod(p,s,a[base+h*step],z[(-1 if inverse else 1)*j*h%p])
                row=[(r+t)%s for r,t in zip(row,term)]
            b[i]=tuple(r*inv%s for r in row)
        a=b
    return a

def cyclic_crt(p,s,k,a,b):
    if k==0:return [a[0]*b[0]%s]
    q=p**k;V=q//p
    def extract(x):
        res=[];prim=[]
        for i in range(V):
            row=x[i*p:(i+1)*p];res.append(sum(row)%s)
            prim.append(tuple((u-row[-1])%s for u in row[:-1]))
        return res,prim
    r,x=extract(a);t,y=extract(b)
    residual=cyclic_crt(p,s,k-1,r,t)
    x=Etensor(p,s,k-1,x);y=Etensor(p,s,k-1,y)
    u=Etensor(p,s,k-1,[Eprod(p,s,f,g) for f,g in zip(x,y)],True)
    out=[]
    inv=pow(p,-1,s)
    for a,b in zip(residual,u):
        last=(a-sum(b))*inv%s
        out += [(v+last)%s for v in b]+[last]
    return out

def choose_primes(q,p):
    q3=q**3;X=max(3,math.isqrt(math.isqrt(q3)))
    while X**4<q3:X+=1
    lim=16*X;ok=[True]*(lim+1);ok[:2]=[False,False]
    for a in range(2,math.isqrt(lim)+1):
        if ok[a]:
            for z in range(a*a,lim+1,a):ok[z]=False
    ps=[]
    for j in range(4):
        z=next(x for x in range((2**j)*X+1,(2**(j+1))*X) if ok[x])
        if z!=p:ps.append(z)
    return ps[:3]
def mixed_conv(F,a,b):
    ps=choose_primes(F.q,F.p);M=math.prod(ps)
    assert M>F.q**2
    cs=[cyclic_crt(F.p,s,F.k,a,b) for s in ps]
    scalars=[(M//s)*pow(M//s,-1,s) for s in ps]
    return [sum(z[i]*c for z,c in zip(cs,scalars))%M for i in range(F.q)]
def dense_product(F,roots):
    n=len(roots);assert n<=F.q
    h=[0]*F.q
    for a in roots:h[a]+=1
    b=[0]+F.log[1:]
    c=mixed_conv(F,h,b)
    y=[0 if h[x] else F.exp[c[x]%(F.q-1)] for x in range(F.q)]
    z=all_interp(F,y)
    if n==F.q:
        z[1]=F.sub(z[1],1);z.append(1)
    z=z[:n+1]
    return z,y,c
def divexact(F,a,b):
    a=a[:]
    while len(a)>1 and a[-1]==0:a.pop()
    n=len(a);m=len(b)
    if n<m:
        assert not any(a);return [0]
    q=[0]*(n-m+1)
    for i in range(n-1,m-2,-1):
        x=a[i];q[i-m+1]=x
        for j,z in enumerate(b):a[i-m+1+j]=F.sub(a[i-m+1+j],F.mul(x,z))
    assert not any(a);return q
def subset_interp(F,xs,ys):
    S=set(xs);B=[x for x in range(F.q) if x not in S]
    Q,qval,_=dense_product(F,B)
    v=[0]*F.q
    for x,y in zip(xs,ys):v[x]=F.mul(y,qval[x])
    out=divexact(F,all_interp(F,v),Q)
    return out+[0]*(len(xs)-len(out))
def large_product(F,roots):
    C=Counter(roots);bits=max(C.values(),default=0).bit_length()
    z=[1];thr=max(1,F.q//max(1,F.q.bit_length()))
    for j in reversed(range(bits)):
        T=[a for a,c in C.items() if c>>j&1]
        v=dense_product(F,T)[0] if len(T)>=thr else prod_naive(F,T)
        z=pconv(F,pconv(F,z,z),v)
    return z

checks=Counter()
for p,h in [(2,[1]),(3,[1]),(5,[1]),(2,[1,1]),(2,[1,1,0]),(2,[1,1,0,0]),(3,[1,0]),(3,[1,2,0]),(5,[2,0]),(7,[1,0]),(11,[1])]:
    F=Field(p,h);q=F.q
    for _ in range(15):
        a=rng.sample(range(q),rng.randint(0,q));b=[rng.randrange(q) for _ in range(q)]
        A=[int(x in a) for x in range(q)]
        C=mixed_conv(F,A,b)
        assert C==[sum(A[x]*b[F.sub(z,x)] for x in range(q)) for z in range(q)]
        checks['exact auxiliary field CRT convolution']+=1
        n=rng.randrange(q+1);f=[rng.randrange(q) for _ in range(n+q//2+1)]
        y=all_eval(F,f);assert y==[horner(F,f,x) for x in range(q)]
        a=[rng.randrange(q) for _ in range(q)]
        assert all_eval(F,all_interp(F,a))==a
        checks['chirp full-field eval/interp']+=1
    for roots in [[],[0]*q,[q-1]*q,list(range(q)),[0],[1]]+[[rng.randrange(q) for _ in range(rng.randrange(q+1))] for _ in range(12)]:
        v,y,c=dense_product(F,roots)
        assert v==prod_naive(F,roots)
        for x in range(q):
            w=1
            for a in roots:
                if a!=x:w=F.mul(w,F.sub(x,a))
            assert F.exp[c[x]%(q-1)]==w
        checks['root product and exclusion products']+=1
    for n in [1,q,rng.randrange(1,q+1),rng.randrange(1,q+1),rng.randrange(1,q+1)]:
        T=rng.sample(range(q),n);a=[rng.randrange(q) for _ in T];vals=[horner(F,a,x) for x in T]
        assert subset_interp(F,T,vals)==a
        checks['arbitrary subset interpolation']+=1
    for roots in [[rng.randrange(q) for _ in range(rng.randrange(q+1,3*q+1))] for _ in range(4)]+[[0]*(2*q+3)]:
        assert large_product(F,roots)==prod_naive(F,roots)
        checks['binary multiplicity layers and sparse switching']+=1
F=Field(2,[1,1,0,1,1,0,0,0])
for _ in range(300):
    a,b=rng.randrange(F.q),rng.randrange(F.q)
    assert F.add(a,b)==F.naive_add(a,b)
    assert F.table_mul(a,b)==F.naive_mul(a,b)==F.mul(a,b)
    checks['block arithmetic and coset log prep']+=1
for k,v in checks.items():print(f'{k}: {v}')
print('PASS: all exact identity tests (naive small kernels, not timing evidence)')
