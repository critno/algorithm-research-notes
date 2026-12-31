"""Finite exact checks for central Galois root lifting, noncommutative cyclic
convolution, prime binomial coordinate map, and a local deformation identity.
Small naive polynomial arithmetic; not a complexity benchmark.
"""
from itertools import product
import random,math

class Ext:
    def __init__(self,c,D):self.c=c;self.D=tuple(D);self.d=len(D)-1;self.zero=(0,)*self.d;self.one=(1,)+(0,)*(self.d-1)
    def const(self,x):return (x%self.c,)+(0,)*(self.d-1)
    def add(self,x,y):return tuple((a+b)%self.c for a,b in zip(x,y))
    def neg(self,x):return tuple(-a%self.c for a in x)
    def sub(self,x,y):return self.add(x,self.neg(y))
    def mul(self,x,y):
        z=[0]*(2*self.d-1)
        for i,a in enumerate(x):
            for j,b in enumerate(y):z[i+j]=(z[i+j]+a*b)%self.c
        for i in range(len(z)-1,self.d-1,-1):
            a=z[i]
            for j in range(self.d):z[i-self.d+j]=(z[i-self.d+j]-a*self.D[j])%self.c
        return tuple(z[:self.d])
    def pow(self,x,n):
        y=self.one
        while n:
            if n&1:y=self.mul(y,x)
            x=self.mul(x,x);n//=2
        return y
    def inv(self,x,p=None,r=None):
        if p is None:
            for y in product(range(self.c),repeat=self.d):
                if self.mul(x,y)==self.one:return y
            raise ValueError('nonunit')
        E=Ext(p,self.D);u=E.inv(tuple(a%p for a in x));v=tuple(u)
        for _ in range(r):v=self.mul(v,self.sub(self.const(2),self.mul(x,v)))
        assert self.mul(x,v)==self.one
        return v

def lift(E,p,r,m,u):
    F=Ext(p,E.D)
    assert F.pow(u,m)==F.one and all(F.pow(u,k)!=F.one for k in range(1,m))
    v=tuple(u)
    for k in range(1,r):
        G=Ext(p**(k+1),E.D);err=G.sub(G.pow(v,m),G.one);assert all(a%(p**k)==0 for a in err)
        inv=F.inv(F.mul(F.const(m),F.pow(u,m-1)))
        delta=F.neg(F.mul(tuple(a//(p**k) for a in err),inv))
        v=tuple(x+p**k*y for x,y in zip(v,delta))
    assert E.pow(v,m)==E.one
    vals=[E.pow(v,i) for i in range(m)]
    for i in range(m):
        for j in range(i):
            z=E.sub(vals[i],vals[j]);assert z!=E.zero;assert E.mul(z,E.inv(z,p,r))==E.one
    return v

def matrix_cyclic(E,p,r,m,w,rng):
    def ma(A,B):return tuple(E.add(a,b) for a,b in zip(A,B))
    def scale(A,c):return tuple(E.mul(a,c) for a in A)
    def mm(A,B):
        return tuple(E.add(E.mul(A[2*i],B[j]),E.mul(A[2*i+1],B[2+j])) for i in range(2) for j in range(2))
    def rndmat():return tuple(tuple(rng.randrange(E.c) for _ in range(E.d)) for _ in range(4))
    zero=(E.zero,)*4
    def fft(A,w):
        v=[]
        for k in range(m):
            y=zero
            for j,a in enumerate(A):y=ma(y,scale(a,E.pow(w,j*k)))
            v.append(y)
        return v
    A=[rndmat() for _ in range(m)];B=[rndmat() for _ in range(m)]
    a=fft(A,w);b=fft(B,w);z=fft([mm(x,y) for x,y in zip(a,b)],E.inv(w,p,r));z=[scale(x,E.const(pow(m,-1,E.c))) for x in z]
    ref=[zero for _ in range(m)]
    for i,x in enumerate(A):
        for j,y in enumerate(B):ref[(i+j)%m]=ma(ref[(i+j)%m],mm(x,y))
    assert z==ref
    # ensure reversed coefficient multiplication genuinely differs at least sometimes
    rev=[zero for _ in range(m)]
    for i,x in enumerate(A):
        for j,y in enumerate(B):rev[(i+j)%m]=ma(rev[(i+j)%m],mm(y,x))
    return rev!=ref

def resolvent_test(p,r,axis):
    # scalar central ring Z/p^r with m-th roots, and cyclic cyclotomic quotient A.
    c=p**r;m=axis-1; E=Ext(c,[0,1]);A=Ext(c,[1]*axis)
    u=next((v,) for v in range(1,p) if pow(v,m,p)==1 and all(pow(v,k,p)!=1 for k in range(1,m)))
    w=lift(E,p,r,m,u)[0];g=next(v for v in range(2,axis) if len({pow(v,k,axis) for k in range(m)})==m)
    xx=(0,1)+(0,)*(m-2);gamma=[]
    for j in range(m):
        z=A.zero
        for t in range(m):z=A.add(z,A.mul(A.const(pow(w,-j*t,c)),A.pow(xx,pow(g,t,axis))))
        gamma.append(z)
    lam=A.pow(gamma[1],m);assert all(a==0 for a in lam[1:]) and math.gcd(lam[0],c)==1
    for j in range(1,m):
        u=A.pow(gamma[1],j);i=next(i for i,a in enumerate(gamma[j]) if math.gcd(a,c)==1)
        scalar=(u[i]*pow(gamma[j][i],-1,c))%c;assert math.gcd(scalar,c)==1 and u==A.mul(A.const(scalar),gamma[j])
    return lam[0]

def jets_mul(a,b,mod,H):
    z=[0]*H
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            if i+j<H:z[i+j]=(z[i+j]+x*y)%mod
    return z

def jets_power(a,n,mod,H):
    z=[1]+[0]*(H-1)
    for _ in range(n):z=jets_mul(z,a,mod,H)
    return z

def root_jet(lin,m,mod,H):
    a=[1]+[0]*(H-1)
    for i in range(1,H):
        want=lin if i==1 else 0
        val=jets_power(a,m,mod,H)[i]
        a[i]=(want-val)*pow(m,-1,mod)%mod
    assert jets_power(a,m,mod,H)==[1,lin%mod]+[0]*(H-2)
    return a

def main():
    rng=random.Random(20261231);roots=0;matcount=0;noncomm=0;jets=0
    for p,r,D in [(2,3,[3,1,1]),(3,2,[4,0,1]),(5,2,[7,0,1])]:
        E=Ext(p**r,D);F=Ext(p,D)
        for m in [d for d in range(2,p*p) if (p*p-1)%d==0]:
            u=next(v for v in product(range(p),repeat=2) if F.pow(v,m)==F.one and all(F.pow(v,k)!=F.one for k in range(1,m)))
            w=lift(E,p,r,m,u);roots+=1
            for _ in range(5):noncomm+=matrix_cyclic(E,p,r,m,w,rng);matcount+=1
    for p,r,axis in [(7,3,3),(13,2,5),(17,2,5),(31,2,7)]:
        c=p**r;m=axis-1;lam=resolvent_test(p,r,axis)
        for H in [3,5,9]:
            v=root_jet(lam-1,m,c,H);u=root_jet((lam-1)*pow(lam,-1,c)%c,m,c,H)
            assert jets_power(v,m,c,H)[1]==(lam-1)%c and jets_power(u,m,c,H)[1]==(lam-1)*pow(lam,-1,c)%c
            jets+=2
    print('Lifted roots and unit difference tests:',roots)
    print('Noncommutative matrix cyclic products:',matcount,'with detectable reversed order error:',noncomm)
    print('Prime-axis resolvent unit cases: 4; endpoint jet root cases:',jets)
    print('PASS (central constants and exact finite algebra identities; no complexity benchmark)')
if __name__=='__main__':main()
