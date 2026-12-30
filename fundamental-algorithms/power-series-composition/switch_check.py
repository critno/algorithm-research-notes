"""Exact integer tests for switch.md. Requires check.py in the same folder.
Parameters exercise collisions and nontrivial spectators, not asymptotic densities.
"""
from itertools import combinations, product
from fractions import Fraction
from math import comb
from check import add, negative, Classical, tensor_map, vector, test_product


def selection(l,F,a):
    for y in product((-1,0,1),repeat=l):
        if sum(y)!=a:
            continue
        minus=[S for S in F if all(y[j]==-1 for j in S)]
        if len(minus)!=1:
            continue
        S=minus[0]
        x=tuple(1 if j in S else t for j,t in enumerate(y))
        if [T for T in F if all(x[j]==1 for j in T)]==[S]:
            yield y,x,S


def flat(digits,h):
    z=0
    for d in digits:
        z=z*h+d
    return z


def make(old,l,F,a):
    r=len(F[0])
    k,D,m,b=old.k,old.D,old.m,old.beta
    h=D+2*m
    assert all(len(S)==r and tuple(sorted(S))==S for S in F)
    K=k**r
    keep=list(selection(l,F,a))
    assert keep and len(keep)==len({x for y,x,S in keep})
    start={1:0, 0:m, -1:m+D}
    sizes={1:m, 0:D, -1:m}
    read=[]
    write=[]
    for y,x,S in keep:
        passive=[i for i in range(l) if i not in S]
        for other in product(*(range(sizes[y[j]]) for j in passive)):
            for col in product(range(b),repeat=r):
                for row in product(range(k),repeat=r):
                    entries=[0]*l
                    for j,t in zip(passive,other):
                        entries[j]=start[y[j]]+t
                    for j,i,c in zip(S,row,col):
                        entries[j]=start[-1]+i*b+c
                    read.append(flat(entries,h))
                    for j in S:
                        entries[j]-=m+D
                    write.append(flat(entries,h))
    B=len(read)//K
    assert len(read)==B*K==len(set(read))==len(set(write))
    assert B*K==sum(m**(l-y.count(0))*D**y.count(0) for y,x,S in keep)

    def P(tmb):
        t,mid,bot=tmb[:m],tmb[m:m+D],tmb[m+D:]
        v=add(mid,old.V(bot))
        return add(t,negative(old.WT(v)))+v+bot

    def inverse(tmb):
        t,mid,bot=tmb[:m],tmb[m:m+D],tmb[m+D:]
        return add(t,old.WT(mid))+add(mid,negative(old.V(bot)))+bot

    for _ in range(5):
        v=vector(h)
        assert inverse(P(v))==v==P(inverse(v))
        if hasattr(old, "F"):
            assert not set(old.J)&set(old.K)
            for eps,op in [(1,P),(-1,inverse)]:
                top,bottom=v[:m],v[m+D:]
                mid=old.Finv(v[m:m+D])
                for j in range(m):
                    dst=(j%old.beta)*old.k+j//old.beta
                    mid[old.J[dst]]+=eps*bottom[j]
                    top[j]-=eps*mid[old.K[dst]]
                assert top+old.F(mid)+bottom==op(v)

    class Switch:
        def __init__(self):
            self.k=K
            self.m=K*B
            self.beta=B
            self.D=h**l

        def U(self,z):
            rearranged=[0]*(K*K)
            for n,digits in enumerate(product(range(k*k),repeat=r)):
                i=flat([t//k for t in digits],k)
                j=flat([t%k for t in digits],k)
                rearranged[n]=z[i*K+j]
            zc=tensor_map(old.U,k*k,D,rearranged,r)
            u=[0]*(h**l)
            for index,digits in enumerate(product(range(h),repeat=l)):
                for S in F:
                    if all(m<=digits[j]<m+D for j in S):
                        u[index]+=zc[flat([digits[j]-m for j in S],D)]
            return u

        def V(self,y):
            x=[0]*(h**l)
            for q,t in enumerate(read):
                x[t]=y[(q%K)*B+q//K]
            return tensor_map(P,h,h,x,l)

        def WT(self,z):
            t=tensor_map(inverse,h,h,z,l)
            y=[0]*(K*B)
            for q,j in enumerate(write):
                y[(q%K)*B+q//K]=t[j]
            return y
    result=Switch()
    result.J=read
    result.K=write
    result.F=lambda x:tensor_map(P,h,h,x,l)
    result.Finv=lambda x:tensor_map(inverse,h,h,x,l)
    return result,keep


def proof_counts():
    for r in (2,3,4,8,16,32):
        A=4096*r+2
        l=A*r*r
        num=sum(comb(r,j)*comb(l-r,r-j)*A**j for j in range(r+1))
        Q=Fraction(num,comb(l,r))
        m0=A**r//16
        loss=2*(m0-1)*Q/A**r+Fraction(1,8)
        assert Q<3 and loss<Fraction(1,2)
        retained=Fraction(m0,A**r)*(1-loss)/(8*r+1)
        assert retained>=Fraction(1,576*r)
        print("r =",r,"ell =",l,"collision moment =",round(float(Q),6),
              "rho upper bound =",round(float(1/retained),4))


if __name__=="__main__":
    proof_counts()
    assert all(4*r**3*comb(2*j,j+r) <= j*4**j for j in range(1,10) for r in range(1,j+1))
    assert 16/Fraction(314,100)*Fraction(21,20)**3*(3/(2*Fraction(2718,1000)))**3<1
    print('Single-height bound: 45 integer inequalities and large-j constant passed')
    total=0
    seed=Classical(2,2)
    for L,r,a in [(2,1,-1),(3,1,-1),(3,2,-2)]:
        F=list(combinations(range(L),r))
        alg,kept=make(seed,L,F,a)
        assert len({S for y,x,S in kept})>1
        count=sum(test_product(alg) for _ in range(3))
        total+=count
        print("k,beta,D =", alg.k,alg.beta,alg.D, "checked",count)
    F=[(0,1),(0,2)]
    for a in (-3,-2,-1):
        alg,kept=make(Classical(2,1),4,F,a)
        count=sum(test_product(alg) for _ in range(2))
        total+=count
        print("input height",a,"k,beta,D =",alg.k,alg.beta,alg.D,"checked",count)
    small,_=make(Classical(2,1),2,[(0,),(1,)],-1)
    second,_=make(small,2,[(0,),(1,)],-1)
    total+=test_product(second)
    print("Two levels and combined encoder factorizations passed. All integer entries checked:",total)
