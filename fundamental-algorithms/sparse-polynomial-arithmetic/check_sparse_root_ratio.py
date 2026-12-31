"""Exact rational regression of root decoder, Prony pipeline, signed sparse product
and deterministic validation (deliberately naive BM and polynomial operations).
"""
from fractions import Fraction as F
import random
from collections import defaultdict

def pmul(a,b):
    z=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b): z[i+j]+=x*y
    return z

def evalp(a,x):
    y=0
    for z in reversed(a): y=y*x+z
    return y

def evalsp(f,x): return sum(a*x**e for e,a in f.items())

def denseprod(f,g):
    z=defaultdict(lambda:F(0))
    for i,a in f.items():
        for j,b in g.items(): z[i+j]+=a*b
    return {e:c for e,c in z.items() if c}

def rootpoly(exps):
    d=[1]
    for e in exps: d=pmul(d,[1,-4**e]) # reversed monic denominator
    return d

def decode(d,D):
    if not d or d[0]!=1 or not d[-1]: return None
    t=len(d)-1;E=[(-1)**i*d[i] for i in range(t+1)]
    if any(v<=0 for v in E): return None
    w=[4**(1<<j) for j in range(D.bit_length())]
    exps=[]
    for k in range(1,t+1):
        # greedy: maximal e with 4^e <= 2 E[k]/E[k-1], restricted e<=D.
        r=F(E[k],E[k-1]); a=1; e=0
        for j in reversed(range(len(w))):
            if e+(1<<j)<=D and a*w[j]<=2*r: a*=w[j]; e+=1<<j
        if not (F(2,3)*a<=r<=F(3,2)*a): return None
        if exps and e>=exps[-1]: return None
        exps.append(e)
    if rootpoly(exps)!=d: return None
    return exps

def bm(s):
    C=[F(1)];B=[F(1)];L=0;b=F(1);m=1
    for k in range(len(s)):
        d=s[k]+sum(C[i]*s[k-i] for i in range(1,min(L,len(C)-1)+1))
        if not d:m+=1;continue
        T=C[:];coef=d/b
        if len(C)<len(B)+m:C += [F(0)]*(len(B)+m-len(C))
        for i,v in enumerate(B):C[i+m]-=coef*v
        if 2*L<=k:L=k+1-L;B=T;b=d;m=1
        else:m+=1
    while len(C)>1 and C[-1]==0:C.pop()
    return L,C

def tentative_seq(seq,T,D):
    L,d=bm(seq)
    if L>T or len(d)!=L+1:return None
    if L==0:return {} if not any(seq) else None
    es=decode(d,D)
    if es is None:return None
    N=pmul(seq,d)[:2*T]
    if any(N[L:]):return None
    Dprime=[i*d[i] for i in range(1,len(d))]
    out={}
    for e in es:
        beta=4**e;x=F(1,beta)
        c=-F(beta)*evalp(N[:L],x)/evalp(Dprime,x)
        if not c:return None
        out[e]=c
    if any(evalsp(out,4**k)!=s for k,s in enumerate(seq)):return None
    return out

def tentative(f,g,T,D):
    seq=[F(evalsp(f,4**k)*evalsp(g,4**k)) for k in range(2*T)]
    return tentative_seq(seq,T,D)

def verification(f,g,h,D):
    t=len(h);S=sum(abs(a) for a in f.values())*sum(abs(b) for b in g.values())+sum(abs(c) for c in h.values())
    delta=4**(D*t*(t-1)//2)
    B=2+delta*S
    return evalsp(f,B)*evalsp(g,B)==evalsp(h,B)

def rational_discrete(f):
    d=1
    for x in f.values():d*=F(x).denominator
    return {e:F(x)*d for e,x in f.items()},d

def multiply(f,g):
    if not f or not g:return {},0
    ff,u=rational_discrete(f);gg,v=rational_discrete(g)
    D=max(f)+max(g);T=max(len(f),len(g));attempts=0
    while T<=2*max(len(f)*len(g),len(f),len(g)):
        h=tentative(ff,gg,T,D); attempts+=1
        if h is not None and verification(ff,gg,h,D):return {e:c/(u*v) for e,c in h.items()},attempts
        T*=2
    raise AssertionError('no answer')

def main():
    rng=random.Random(20261231);rootcnt=0;prodcount=0;attemptcount=0;falsecases=0
    for D in [0,1,2,4,16,31,64,127,257,513,1024]:
        for _ in range(15):
            es=rng.sample(range(D+1),rng.randrange(1,min(17,D+1)+1));d=rootpoly(es)
            assert decode(d,D)==sorted(es,reverse=True);rootcnt+=1
    # Nonnegative and negative weights, rational denominators, cancellation,
    # unknown output size, cases where BM must reject an underestimate.
    for z in range(160):
        D=rng.randrange(3,20)
        f={e:F(rng.choice([-4,-2,-1,1,2,3]),rng.randrange(1,5)) for e in rng.sample(range(D),rng.randrange(1,min(6,D)+1))}
        g={e:F(rng.choice([-4,-2,-1,1,2,3]),rng.randrange(1,5)) for e in rng.sample(range(D),rng.randrange(1,min(6,D)+1))}
        out,ntry=multiply(f,g);assert out==denseprod(f,g);prodcount+=1;attemptcount+=ntry
        ff,_=rational_discrete(f);gg,_=rational_discrete(g);DD=max(f)+max(g)
        # Build a false candidate solving its integer moments at a chosen support.
        # t=1 candidate h0 has matching value at x=1, false otherwise.
        h={0:F(evalsp(ff,1)*evalsp(gg,1))};
        if h!=denseprod(ff,gg):
            assert not verification(ff,gg,h,DD);falsecases+=1
        # t=2 gives generally nonintegral candidate weights satisfying moments
        # at 1 and 4. Determinant guarantee is essential here.
        if DD>0:
            e=DD; m0=F(evalsp(ff,1)*evalsp(gg,1));m1=F(evalsp(ff,4)*evalsp(gg,4));
            b=(m1-m0)/(4**e-1);a=m0-b
            h={0:a,e:b};h={k:c for k,c in h.items() if c}
            if h!=denseprod(ff,gg) and len(h)==2:
                assert not verification(ff,gg,h,DD);falsecases+=1
    # Cases with input and structural support much larger than actual output.
    for n in range(2,13):
        f={i:F(1) for i in range(n)}; g={0:F(-1),1:F(1)}
        out,a=multiply(f,g);assert out=={0:-1,n:1};prodcount+=1;attemptcount+=a
        # telescoping bigger two-input example: product x^(n^2)-1
        g=defaultdict(F)
        for j in range(n):g[j*n]-=1;g[j*n+1]+=1
        out,a=multiply(f,dict(g));assert out=={0:-1,n*n:1};prodcount+=1;attemptcount+=a
    print(f'Exact ratio decoder: {rootcnt} random exponent sets, including D up to 1024')
    print(f'Full signed integer/rational products: {prodcount}; attempted sparsity guesses {attemptcount}')
    print(f'False candidates rejected by deterministic height-free verifier: {falsecases}')
    print('PASS (reference BM + dense arithmetic finite regression; theorem uses fast Padé and evaluation)')
if __name__=='__main__':main()
