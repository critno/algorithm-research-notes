"""Small exact tests of cyclotomic-module transform and affine-span discovery."""
import random
from functools import lru_cache
rng=random.Random(21631)
def digits(x,p,k):
    a=[]
    for _ in range(k):a.append(x%p);x//=p
    return a
def enc(a,p):return sum(x*p**i for i,x in enumerate(a))
class K:
    def __init__(self,p,h):self.p=p;self.h=h;self.k=len(h);self.q=p**self.k
    @lru_cache(maxsize=None)
    def add(self,x,y):
        return enc([(a+b)%self.p for a,b in zip(digits(x,self.p,self.k),digits(y,self.p,self.k))],self.p)
    @lru_cache(maxsize=None)
    def neg(self,x):return enc([-a%self.p for a in digits(x,self.p,self.k)],self.p)
    def sub(self,x,y):return self.add(x,self.neg(y))
    @lru_cache(maxsize=None)
    def mul(self,x,y):
        p=self.p;k=self.k;a=digits(x,p,k);b=digits(y,p,k);t=[0]*(2*k-1)
        for i,u in enumerate(a):
            for j,v in enumerate(b):t[i+j]=(t[i+j]+u*v)%p
        for i in range(2*k-2,k-1,-1):
            for j,z in enumerate(self.h):t[i-k+j]=(t[i-k+j]-t[i]*z)%p
        return enc(t[:k],p)
    @lru_cache(maxsize=None)
    def pow(self,x,j):
        if j<0:
            assert x;j%=self.q-1
        z=1
        while j:
            if j&1:z=self.mul(z,x)
            x=self.mul(x,x);j//=2
        return z
    def span(self,b):
        a=[0]
        for x in b:
            a=[self.add(y,self.mul(j,x)) for j in range(self.p) for y in a]
        return a
    def lin_eval(self,c,x):
        y=0;u=x
        for a in c:
            y=self.add(y,self.mul(a,u));u=self.pow(u,self.p)
        return y
    def discover(self,vs):
        B=[];c=[1]
        for x in vs:
            u=self.lin_eval(c,x)
            if u:
                B.append(x);coef=self.pow(u,self.p-1)
                D=[0]*(len(c)+1)
                for i,z in enumerate(c):
                    D[i+1]=self.pow(z,self.p);D[i]=self.sub(D[i],self.mul(coef,z))
                c=D
        V=self.span(B)
        assert set(vs)<=set(V)
        assert len(set(V))==len(V)
        assert [x for x in range(self.q) if self.lin_eval(c,x)==0]==sorted(V)
        return B
def zpow(p,j):
    z=[0]*(p-1);i=j%p
    if i==p-1:z=[-1]*(p-1)
    else:z[i]=1
    return z
def rmul(p,a,b):
    c=[0]*(p-1)
    for i,u in enumerate(a):
        for j,v in enumerate(b):
            r=(i+j)%p;t=u*v
            if r==p-1:c=[x-t for x in c]
            else:c[r]+=t
    return c
def mact(F,a,b):
    p=F.p;c=[1]*(p-1)
    for i,u in enumerate(a):
        if u==0:continue
        for j,v in enumerate(b):
            if v==1:continue
            r=(i+j)%p
            z=F.pow(v,u)
            if r==p-1:c=[F.mul(x,F.pow(z,-1)) for x in c]
            else:c[r]=F.mul(c[r],z)
    return c
def dft(F,a,d,module=False,inv=False):
    p=F.p;z=[zpow(p,i) for i in range(p)];a=list(a);N=p**d
    for t in range(d):
        h=p**t;b=a[:]
        for i in range(N):
            j=(i//h)%p;base=i-j*h
            out=[int(module)]*(p-1)
            for v in range(p):
                c=z[(-1 if inv else 1)*j*v%p]
                u=a[base+v*h]
                t=mact(F,c,u) if module else rmul(p,c,u)
                out=[F.mul(x,y) for x,y in zip(out,t)] if module else [x+y for x,y in zip(out,t)]
            b[i]=out
        a=b
    return a
def verify(F,B,counts):
    p=F.p;d=len(B);N=p**d;V=F.span(B)
    R=[F.pow(b,p**(F.k-d)) for b in B]
    RV=F.span(R)
    assert [F.pow(x,N) for x in RV]==V
    A=[[x]+[0]*(p-2) for x in counts]
    C=[[x or 1]+[1]*(p-2) for x in RV]
    a=dft(F,A,d);b=dft(F,C,d,module=True)
    assert all(abs(z)<=sum(counts) for row in a for z in row)
    v=dft(F,[mact(F,x,y) for x,y in zip(a,b)],d,module=True,inv=True)
    direct=[]
    for x in V:
        t=1
        for y,e in zip(V,counts):
            if y!=x and e:t=F.mul(t,F.pow(F.sub(x,y),e))
        direct.append([t]+[1]*(p-2))
    assert v==direct
    # leading nonzero coefficient is exactly the exclusion product, ordinary value vanishes at roots
    for i,x in enumerate(V):
        t=1
        for y,e in zip(V,counts):
            if e:t=F.mul(t,F.pow(F.sub(x,y),e))
        assert t==(0 if counts[i] else v[i][0])
checks=0;span_checks=0
for p,h in [(2,[1,1,0,0,1]),(2,[1,1,0,1,1,0,0,0]),(3,[1,2,0]),(5,[2,0]),(7,[1,0])]:
    # use x^5+x+1? first polynomial x^5+x^4+x+1 is reducible; replace with known x^5+x^2+1.
    if p==2 and len(h)==5:h=[1,0,1,0,0]
    F=K(p,h)
    for d in range(1,min(F.k,3)+1):
        for _ in range(6):
            B=[]
            for j in range(d):
                V=set(F.span(B));b=rng.choice([x for x in range(F.q) if x not in V]);B.append(b)
            V=F.span(B);N=len(V)
            for cnt in ([rng.randrange(4) for _ in V],[rng.randrange(2) for _ in V]):
                verify(F,B,cnt);checks+=1
            T=rng.sample(V,rng.randint(1,N));D=F.discover(T)
            assert set(T)<=set(F.span(D));span_checks+=1
print("exact rooted cyclotomic-module convolution cases:",checks)
print("linearized span discovery cases:",span_checks)
print("PASS: affine-subspace root weight identities; naive local transforms, no asymptotic timing")
