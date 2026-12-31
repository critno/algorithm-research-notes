from fractions import Fraction as F
import random
from check_sparse_root_ratio import denseprod,evalsp,rational_discrete,tentative_seq

def div_verify(ff,gg,h,D,a):
    t=len(h);P=1
    for k in range(t):
        v=abs(evalsp(gg,a*4**k));assert v.denominator==1 and v!=0;P*=v
    delta=P*4**(D*t*(t-1)//2)*a**D
    S=sum(abs(x) for x in ff.values())+sum(abs(x) for x in gg.values())*sum(abs(x) for x in h.values())
    B=2+delta*S
    return evalsp(ff,B)==evalsp(gg,B)*evalsp(h,B)

def divide(f,g):
    if not g:raise ValueError('zero divisor')
    if not f:return {},0
    ff,u=rational_discrete(f);gg,v=rational_discrete(g)
    D=max(f)-max(g)
    if D<0:return None,0
    a=2+sum(abs(x) for x in gg.values());assert a.denominator==1
    T=min(D+1,max(len(f),len(g)));count=0
    while True:
        seq=[]
        for k in range(2*T):
            v1=evalsp(gg,a*4**k);assert v1!=0
            seq.append(F(evalsp(ff,a*4**k),v1))
        h=tentative_seq(seq,T,D);count+=1
        if h is not None:
            h={e:F(c,a**e) for e,c in h.items()}
            if div_verify(ff,gg,h,D,a):return {e:c*v/u for e,c in h.items()},count
        if T==D+1:return None,count
        T=min(D+1,T*2)

def main():
    rng=random.Random(20261229);cnt=0;tries=0;invalid=0;false=0
    for z in range(120):
        g={e:F(rng.choice([-3,-1,1,2]),rng.randrange(1,5)) for e in rng.sample(range(8),rng.randrange(1,5))}
        h={e:F(rng.choice([-3,-1,1,2]),rng.randrange(1,5)) for e in rng.sample(range(12),rng.randrange(1,6))}
        f=denseprod(g,h);got,a=divide(f,g);assert got==h;cnt+=1;tries+=a
        ff,_=rational_discrete(f);gg,_=rational_discrete(g);D=max(f)-max(g);x=2+sum(abs(c) for c in gg.values())
        # A false candidate with first moment exactly matching, denominator from g(x).
        q={0:F(evalsp(ff,x),evalsp(gg,x))};
        if not any(q.values()):continue
        if denseprod(gg,q)!=ff:
            assert not div_verify(ff,gg,q,D,x);false+=1
    # sparse input and dense exact quotient, must double without prior sparsity.
    for n in [2,3,5,9,13,21,35]:
        f={0:F(-1),n:F(1)};g={0:F(-1),1:F(1)}
        q,a=divide(f,g);assert q=={e:1 for e in range(n)};cnt+=1;tries+=a
    for n in range(2,13):
        f={0:F(1),n:F(1)};g={0:F(-1),1:F(1)}
        q,a=divide(f,g);assert q is None;invalid+=1;tries+=a
    print(f'Exact sparse quotient cases {cnt}, guesses across valid/invalid {tries}, invalid divisibilities {invalid}')
    print(f'False rational moment-matching quotient candidates rejected {false}')
    print('PASS (naive finite exact rational reference; no arithmetic benchmark)')
if __name__=='__main__':main()
