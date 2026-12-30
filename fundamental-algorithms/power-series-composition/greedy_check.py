"""Deterministic mask selection and reduction checks. Python 3.10+."""
from itertools import combinations
from math import comb
from fractions import Fraction
from random import Random


def greedy(r):
    A=4
    l=4*r*r
    count=A**r//16
    masks=[sum(1<<i for i in S) for S in combinations(range(l),r)]
    scores=[0]*len(masks)
    selected=[]
    cost=0
    for j in range(count):
        t=min(range(len(scores)),key=scores.__getitem__)
        assert scores[t]*len(scores)<=sum(scores)
        cost+=scores[t]
        S=masks[t]
        selected.append(S)
        for k,T in enumerate(masks):
            scores[k]+=A**(S&T).bit_count()
    moment=Fraction(sum(comb(r,k)*comb(l-r,r-k)*A**k for k in range(r+1)),comb(l,r))
    assert 2*cost<=moment*count*(count-1)
    success=Fraction(7*count,8*A**r)-Fraction(4*cost,A**(2*r))
    assert success>=Fraction(1,64)
    print("greedy r =",r,"masks =",count,"ordered weight =",2*cost,"mass lower bound =",success)

    # Work only on the union and count all remaining coordinates by a generating polynomial.
    merged=0
    for S in selected:
        merged|=S
    h=merged.bit_count()
    if h<=12:
        from itertools import product
        hist={}
        active=[i for i in range(l) if merged>>i&1]
        U=list(set(selected))
        for y in product((-1,0,1),repeat=h):
            neg=sum(1<<i for i,t in zip(active,y) if t==-1)
            pos=sum(1<<i for i,t in zip(active,y) if t==1)
            S=[T for T in U if T&neg==T]
            if len(S)!=1:
                continue
            pos|=S[0]
            if [T for T in U if T&pos==T]!=S:
                continue
            for j in range(2*(l-h)+1):
                a=sum(y)+j-(l-h)
                hist[a]=hist.get(a,0)+2**y.count(0)*comb(2*(l-h),j)
        a=max((a for a in hist if abs(a+r)<=4*r),key=hist.__getitem__)
        assert 576*r*hist[a]>=4**l
        print("Exact selected height =",a,"mass =",Fraction(hist[a],4**l))


def reduction():
    rng=Random(1642)
    count=0
    for c in (2,3,4,5,6,8,9,12,25):
        for n in (1,2,3,4,6):
            length=4*c*n
            a,b=([rng.randrange(c) for _ in range(n)] for _ in range(2))
            # Sparse explicit powers of G = x + x^(2cn) B(x^c)
            G={1:1}
            G.update({2*c*n+c*i:t for i,t in enumerate(b)})
            gpow={0:1}
            answer=[0]*length
            for j in range(1,c*(n-1)+2):
                nex={}
                for i,u in gpow.items():
                    for k,v in G.items():
                        if i+k<length:
                            nex[i+k]=(nex.get(i+k,0)+u*v)%c
                gpow=nex
                if j%c==1:
                    for i,z in gpow.items():
                        answer[i]=(answer[i]+z*a[j//c])%c
            for j in range(2*n-1):
                assert answer[2*c*n+c*j]==sum(a[i]*b[j-i] for i in range(n) if 0<=j-i<n)%c
                count+=1
    print("Convolution via composition over 9 residue rings, verified entries =",count)


if __name__=="__main__":
    for r in (2,3,4):
        greedy(r)
    reduction()
