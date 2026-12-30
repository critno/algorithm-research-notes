"""Exact checks for the iterative wide-matrix construction. Python 3.9+.
No external packages. All local tensor contractions are performed over Z.
Only miniature arities are evaluated numerically. The production parameters
are checked with exact rational arithmetic, without building huge arrays.
"""
from itertools import combinations, product
from math import comb, log, prod
from fractions import Fraction
from random import Random

rng = Random(1642)


def add(x,y):
    assert len(x)==len(y)
    return [a+b for a,b in zip(x,y)]


def negative(x):
    return [-a for a in x]


def tensor_map(f, a, b, x, l):
    assert len(x)==a**l
    for j in range(l):
        n=a**(l-j-1)
        y=[0]*(b**(j+1)*n)
        for prefix in range(b**j):
            for suffix in range(n):
                base=prefix*a*n+suffix
                vec=f(x[base:base+a*n:n])
                assert len(vec)==b
                base=prefix*b*n+suffix
                y[base:base+b*n:n]=vec
        x=y
    return x


class Classical:
    """Standard k by k times k by beta."""
    def __init__(self,k=2,beta=1):
        self.k=k
        self.beta=beta
        self.m=k*beta
        self.D=k*self.m

    def U(self,z):
        return [a for a in z for _ in range(self.beta)]

    def V(self,y):
        return y*self.k

    def WT(self,t):
        return [sum(t[(i*self.k+j)*self.beta+c] for j in range(self.k))
                for i in range(self.k) for c in range(self.beta)]


def lift(old,l,r,pad=0):
    """Use the three maps of section 3, including the final left identification."""
    k, beta, D, m=old.k,old.beta,old.D,old.m
    a,b,h=D+m,k*k+1,D+2*m
    newk=k**r
    newbeta=comb(l,r)*beta**r*D**(l-r)

    def local_U(t):
        return [x+t[-1] for x in old.U(t[:-1])] + [t[-1]]*(2*m)

    def local_V(t):
        y,v=t[:m],t[m:]
        x=add(old.V(y),v)
        return x+negative(old.WT(x))+negative(y)

    def local_WT(t):
        x,y,z=t[:D],t[D:D+m],t[D+m:]
        return add(old.WT(x),y)+add(x,old.V(z))

    def index(pattern, ext, inter, base, ext_len):
        v=0
        i=j=0
        for z in range(l):
            if z in pattern:
                v=v*base+ext[i]
                i+=1
            else:
                v=v*base+ext_len+inter[j]
                j+=1
        return v

    patterns=list(combinations(range(l), r))
    def digits(base,num):
        return product(range(base),repeat=num)

    left=[]
    take=[]
    for mask in patterns:
        for i,I in enumerate(digits(k,r)):
            for j,J in enumerate(digits(k,r)):
                ext=[x*k+y for x,y in zip(I,J)]
                left.append((index(mask,ext,[0]*(l-r),b,k*k),i*newk+j))
        for C in digits(beta,r):
            for col in digits(D,l-r):
                for I in digits(k,r):
                    ext=[x*beta+y for x,y in zip(I,C)]
                    take.append(index(mask,ext,col,a,m))
    assert len(set(take))==len(take)==newk*newbeta
    assert len(set(i for i,j in left))==len(left)==len(patterns)*newk**2

    class Lifted:
        def __init__(self):
            self.k=newk
            self.beta=newbeta
            self.m=self.k*self.beta
            self.D=h**l+pad

        def U(self,z):
            x=[0]*b**l
            for i,j in left:
                x[i]=z[j]
            return tensor_map(local_U,b,h,x,l)+[0]*pad

        def V(self,y):
            x=[0]*a**l
            for j,t in enumerate(take):
                x[t]=y[(j%newk)*newbeta+j//newk]
            return tensor_map(local_V,a,h,x,l)+[0]*pad

        def WT(self,t):
            x=tensor_map(local_WT,h,a,t[:h**l],l)
            y=[0]*self.m
            for j,t in enumerate(take):
                y[(j%newk)*newbeta+j//newk]=x[t]
            return y
    return Lifted()


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def vector(n):
    return [rng.randrange(-5,6) for _ in range(n)]


def test_product(T):
    k,b=T.k,T.beta
    Z=vector(k*k)
    Y=vector(k*b)
    zu,yv=T.U(Z),T.V(Y)
    assert len(zu)==len(yv)==T.D
    actual=T.WT([x*y for x,y in zip(zu,yv)])
    expected=[dot(Z[i*k:(i+1)*k],Y[c::b]) for i in range(k) for c in range(b)]
    assert actual==expected
    for modulus in (2,3,4,6,9):
        assert [x%modulus for x in actual]==[x%modulus for x in expected]
    return len(expected)


def test_correction():
    # Generic linear maps W,V,U, with no assumption on what tensor they encode.
    for m in (1,3,6):
        for D in (1,5,11):
            for _ in range(8):
                W,V=[vector(m) for _ in range(D)],[vector(m) for _ in range(D)]
                X,Y=vector(m),vector(m)
                u,v,z=vector(D),vector(D),vector(D)
                z0=vector(1)[0]
                wx=[dot(r,X) for r in W]
                vy=[dot(r,Y) for r in V]
                vpart=add(vy,v)
                a=add(wx,u)+X+[dot(r,u) for r in zip(*V)]
                b=vpart+[-dot(r,vpart) for r in zip(*W)]+negative(Y)
                c=[q+z0 for q in z]+[z0]*(2*m)
                lhs=sum(i*j*k for i,j,k in zip(a,b,c))
                rhs=z0*dot(u,v)+sum(t*(x*y+x*q+y*p+p*q)
                    for x,y,p,q,t in zip(wx,vy,u,v,z))
                assert lhs==rhs
    print('Local integer correction: 72 trials passed')


def constants():
    for d,l,r,upper in [(35,55,3,Fraction(109,2)),(90,145,4,144)]:
        H=comb(l,r)
        ratio=Fraction((d+2)**l,H*d**(l-r))
        growth=2*ratio*(1-Fraction(d+1,d+2)**l)
        assert ratio<d and growth<upper<l
        print('d,l,r =', d,l,r, 'rho =',float(ratio),
              'linear factor =',float(growth),'alpha =',log(r,l))
    # For all real padding ratios d>0, not just integers.
    for r in range(2,9):
        for l in range(r,5000):
            ok=(2*l)**l <= comb(l,r)*(r-1)**(r-1)*(2*(l-r+1))**(l-r+1)
            if r<5 and ok:
                assert l=={2:12,3:46,4:145}[r]
                print('Minimum tensor power for r =',r,':',l)
                break
            if r>=5 and l**286>r**1000:
                print('No admissible l with alpha >= 0.286 for r =',r)
                break
            assert not ok
        else:
            raise AssertionError('search bound too low')
    assert 46**286<3**1000 and 12**286>2**1000 and 145**286>4**1000

if __name__=='__main__':
    constants()
    test_correction()
    seed=Classical(2,1)
    first=lift(seed,2,1,pad=3)
    instances=[first,lift(seed,3,2),lift(Classical(2,2),3,2,pad=7),
               lift(first,2,1),lift(first,2,2,pad=1)]
    total=0
    for alg in instances:
        count=sum(test_product(alg) for _ in range(4))
        total+=count
        print('k,beta,D =',alg.k,alg.beta,alg.D,'verified entries:',count)
    print('All checks passed. Integer matrix entries tested:',total)
