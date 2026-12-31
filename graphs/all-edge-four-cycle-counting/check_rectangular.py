#!/usr/bin/env python3
"""Certified rational exponent inequalities and actual mixed-radix contraction/gradient tests."""
from fractions import Fraction as F
from itertools import product
from random import Random
from check import AL,BE,GA

def om(k,p):return k+p+k*k/(4*p)

def margins():
    d=F(179,400); k=1-d; target=1+d
    bands=[(d/2,F(9,40),F(13,20)),(F(9,40),F(117,500),F(16,25)),(F(117,500),F(1,4),F(3,5)),(F(1,4),F(29,100),k)]
    last=d/2
    for lo,hi,p in bands:
        assert lo==last and k<=p<=1-hi and k+p>1
        T=om(k,p);q=T*(1-1/(k+p));a=1-lo-p+T;b=1+hi+q
        assert a<target and b<target
        print(f'band [{lo},{hi}] p={p}: product={a}, wedge={b}, margins={target-a},{target-b}')
        last=hi
    high_tile=F(3,2)+F(9,8)-2*d-last
    high_square=F(3,2)+F(9,8)-3*d
    grouping=1+k-F(1,2)
    assert last<d and high_tile<target and high_square<target and grouping<target
    print('high tile',high_tile,'all-high tile',high_square,'group scan',grouping,'target',target)

def zmat(a,b):return [[0]*b for _ in range(a)]
# Base rank 14 for 2x2 times 2x4 by two 2x2 Strassen column panels.
def base(kind,t,i,j):
    panel,r=divmod(t,7)
    if kind==0:return AL[r][2*i+j]
    if j//2!=panel:return 0
    return (BE if kind==1 else GA)[r][2*i+j%2]

def coeff(kind,term,i,j):
    a,b=(2,2) if kind==0 else (2,4);v=1
    for t in reversed(term):
        i,x=divmod(i,a);j,y=divmod(j,b);v*=base(kind,t,x,y)
    assert i==0 and j==0
    return v

def leaf_forward(X,Y,d):
    a=2**d;c=4**d;Z=zmat(a,c)
    for term in product(range(14),repeat=d):
        x=sum(coeff(0,term,i,j)*X[i][j] for i,j in product(range(a),repeat=2))
        y=sum(coeff(1,term,i,j)*Y[i][j] for i,j in product(range(a),range(c)))
        for i,j in product(range(a),range(c)):Z[i][j]+=coeff(2,term,i,j)*x*y
    return Z

def leaf_backward(X,Y,E,d):
    # The same rank terms with cyclically permuted tensor legs: explicit
    # evaluation of E Y^T and X^T E via rank formula, not an autodiff tape.
    a=2**d;c=4**d;GX=zmat(a,a);GY=zmat(a,c)
    for term in product(range(14),repeat=d):
        x=sum(coeff(0,term,i,j)*X[i][j] for i,j in product(range(a),repeat=2))
        y=sum(coeff(1,term,i,j)*Y[i][j] for i,j in product(range(a),range(c)))
        z=sum(coeff(2,term,i,j)*E[i][j] for i,j in product(range(a),range(c)))
        for i,j in product(range(a),repeat=2):GX[i][j]+=coeff(0,term,i,j)*y*z
        for i,j in product(range(a),range(c)):GY[i][j]+=coeff(1,term,i,j)*x*z
    return GX,GY

def stream(A,B,W,w,coarse,leaf):
    a=2**leaf;c=4**leaf;g=[0]*len(w);value=0
    for term in product(range(14),repeat=coarse):
        X,Y=zmat(a,a),zmat(a,c)
        for i,j,e in A:
            u,x=divmod(i,a);v,y=divmod(j,a);X[x][y]+=coeff(0,term,u,v)*w[e]
        for i,j,e in B:
            u,x=divmod(i,a);v,y=divmod(j,c);Y[x][y]+=coeff(1,term,u,v)*w[e]
        Z=leaf_forward(X,Y,leaf);E=zmat(a,c)
        for i,j,e,f in W:
            u,x=divmod(i,a);v,y=divmod(j,c);z=4*coeff(2,term,u,v);q=z*Z[x][y]
            value+=q*w[e]*w[f];g[e]+=q*w[f];g[f]+=q*w[e];E[x][y]+=z*w[e]*w[f]
        GX,GY=leaf_backward(X,Y,E,leaf)
        for i,j,e in A:
            u,x=divmod(i,a);v,y=divmod(j,a);g[e]+=coeff(0,term,u,v)*GX[x][y]
        for i,j,e in B:
            u,x=divmod(i,a);v,y=divmod(j,c);g[e]+=coeff(1,term,u,v)*GY[x][y]
    return value,g

def brute(A,B,W,w):
    g=[0]*len(w);value=0
    for i,j,e,f in W:
        for x,h,u in A:
            if x!=i:continue
            for h2,y,v in B:
                if h2!=h or y!=j:continue
                ids=(e,f,u,v);q=4
                for k in ids:q*=w[k]
                value+=q
                for l,k in enumerate(ids):
                    q=4
                    for l2,k2 in enumerate(ids):
                        if l2!=l:q*=w[k2]
                    g[k]+=q
    return value,g

def main():
    margins();rng=Random(579400);tests=0;grad_checks=0
    for coarse,leaf,repeat in [(0,1,15),(1,1,25),(2,1,8),(0,2,3),(1,0,25),(2,0,15)]:
        R=2**(coarse+leaf);C=4**(coarse+leaf)
        for _ in range(repeat):
            a=rng.randint(1,R);b=rng.randint(1,R);c=rng.randint(1,C)
            w=[rng.randrange(-5,6) for _ in range(23)]
            A=[(rng.randrange(a),rng.randrange(b),rng.randrange(len(w))) for _ in range(25)]
            B=[(rng.randrange(b),rng.randrange(c),rng.randrange(len(w))) for _ in range(30)]
            W=[(rng.randrange(a),rng.randrange(c),rng.randrange(len(w)),rng.randrange(len(w))) for _ in range(35)]
            got=stream(A,B,W,w,coarse,leaf);want=brute(A,B,W,w)
            assert got==want,(coarse,leaf,a,b,c,got,want)
            tests+=1;grad_checks+=len(w)
    print('actual rectangular rank forward/reverse contractions',tests,'gradient entries',grad_checks,'all pass')
if __name__=='__main__':main()
