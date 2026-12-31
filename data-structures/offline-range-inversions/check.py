#!/usr/bin/env python3
"""Small exact checks of the actual rank-term streaming identities (not asymptotic speed measurements)."""
from itertools import product
from random import Random
from collections import defaultdict, Counter
# Strassen formulas (M1..M7), row-major coefficient tables A,B,C.
AL=((1,0,0,1),(0,0,1,1),(1,0,0,0),(0,0,0,1),(1,1,0,0),(-1,0,1,0),(0,1,0,-1))
BE=((1,0,0,1),(1,0,0,0),(0,1,0,-1),(-1,0,1,0),(0,0,0,1),(1,1,0,0),(0,0,1,1))
GA=((1,0,0,1),(0,0,1,-1),(0,1,0,1),(1,0,1,0),(-1,1,0,0),(0,0,0,1),(1,0,0,0))

def zmat(s):return [[0]*s for _ in range(s)]
def coeff(tab,term,a,b):
    z=1
    for i,k in enumerate(reversed(term)):
        z*=tab[k][2*((a>>i)&1)+((b>>i)&1)]
    return z

def suffix(tab,term,fixed,bound,vary_row):
    """Sum coeff over strictly larger varying coarse index, via digit DP."""
    d=len(term); ws=[]
    for ell,k in enumerate(term):
        digit=(fixed>>(d-ell-1))&1
        ws.append(tuple(tab[k][2*x+digit if vary_row else 2*digit+x] for x in (0,1)))
    total=0; pref=1; later=[1]*(d+1)
    for ell in range(d-1,-1,-1):later[ell]=later[ell+1]*sum(ws[ell])
    for ell in range(d):
        bit=(bound>>(d-ell-1))&1
        if bit==0:total+=pref*ws[ell][1]*later[ell+1]
        pref*=ws[ell][bit]
    return total

def stream(A,B,K,s,mask,prefix=False):
    """A/B list of nonzero triples; prefix: A raw rows, B raw columns."""
    d=0
    while (1<<d)*s<K:d+=1
    out=[0]*len(mask)
    for term in product(range(7),repeat=d):
        X,Y=zmat(s),zmat(s)
        for i,j,v in A:
            a,x=divmod(i,s);b,y=divmod(j,s)
            if prefix:
                X[0][y]+=v*suffix(AL,term,b,a,True)
            X[x][y]+=v*coeff(AL,term,a,b)
        for i,j,v in B:
            a,x=divmod(i,s);b,y=divmod(j,s)
            if prefix:
                Y[x][0]+=v*suffix(BE,term,a,b,False)
            Y[x][y]+=v*coeff(BE,term,a,b)
        if prefix:
            for i in range(1,s):
                for j in range(s):X[i][j]+=X[i-1][j]
            for i in range(s):
                for j in range(1,s):Y[i][j]+=Y[i][j-1]
        Z=[[sum(X[i][k]*Y[k][j] for k in range(s))for j in range(s)]for i in range(s)]
        for u,(i,j) in enumerate(mask):
            a,x=divmod(i,s);b,y=divmod(j,s)
            out[u]+=coeff(GA,term,a,b)*Z[x][y]
    return out

def naive(A,B,K,mask,prefix=False):
    X,Y=zmat(K),zmat(K)
    for i,j,v in A:X[i][j]+=v
    for i,j,v in B:Y[i][j]+=v
    if prefix:
        for i in range(1,K):
            for j in range(K):X[i][j]+=X[i-1][j]
        for i in range(K):
            for j in range(1,K):Y[i][j]+=Y[i][j-1]
    return [sum(X[i][k]*Y[k][j] for k in range(K))for i,j in mask]

def inv(a,l,r):return sum(a[i]>a[j]for i in range(l,r)for j in range(i+1,r))
def batch(a,block,threshold,leaf):
    n=len(a); vals={x:i for i,x in enumerate(sorted(set(a)))};L=max(1,(len(vals)-1).bit_length());K=(n+block-1)//block
    bounds=[min(i*block,n)for i in range(K+1)];qs=[(l,r)for l in range(n+1)for r in range(l,n+1)]
    interior=[];mask=[];ans=[]
    F=[inv(a,0,i)for i in range(n+1)]
    for l,r in qs:
        x=next(i for i,b in enumerate(bounds)if b>=l);y=max(i for i,b in enumerate(bounds)if b<=r)
        if x>y:
            ans.append(inv(a,l,r));interior.append(None);continue
        aa,bb=bounds[x],bounds[y]
        tail=sum(a[i]>a[j]for i in range(l,aa)for j in range(i+1,r))+sum(a[i]>a[j]for j in range(bb,r)for i in range(aa,j))
        interior.append(len(mask));mask.extend(((x,y),(x,x)));ans.append(F[bb]-F[aa]+tail)
    total=[0]*len(mask)
    for bit in range(L-1,-1,-1):
        hs=defaultdict(Counter);ls=defaultdict(Counter)
        for j,v in enumerate(a):
            k=vals[v]; t=k>>(bit+1);(hs if (k>>bit)&1 else ls)[t][j//block+1]+=1
        heavy=[t for t in hs.keys()|ls.keys() if sum(hs[t].values())+sum(ls[t].values())>threshold]
        idx={t:i for i,t in enumerate(heavy)};H=[];Lo=[]
        for t,i in idx.items():
            H.extend((r,i,v)for r,v in hs[t].items());Lo.extend((i,r,v)for r,v in ls[t].items())
        if heavy:
            q=stream(H,Lo,max(K+1,len(heavy)),leaf,mask,True);total=[u+v for u,v in zip(total,q)]
        for t in (hs.keys()|ls.keys())-idx.keys():
            for k,(l,r)in enumerate(mask):
                total[k]+=sum(v for i,v in hs[t].items()if i<=l)*sum(v for j,v in ls[t].items()if j<=r)
    for k,i in enumerate(interior):
        if i is not None:ans[k]-=total[i]-total[i+1]
    assert ans==[inv(a,l,r)for l,r in qs],(a,block,threshold,leaf,[(q,x,inv(a,*q))for q,x in zip(qs,ans)if x!=inv(a,*q)])
    return len(qs)

def main():
    rng=Random(40131);checked=0;suff=0
    for d in range(4):
        for term in product(range(7),repeat=d):
            for a,b in product(range(1<<d),repeat=2):
                for tab,vary in [(AL,True),(BE,False)]:
                    x=suffix(tab,term,b if vary else a,a if vary else b,vary)
                    y=sum(coeff(tab,term,i,b)for i in range(a+1,1<<d)) if vary else sum(coeff(tab,term,a,j)for j in range(b+1,1<<d))
                    assert x==y;suff+=1
    for it in range(300):
        K=rng.randint(1,13);s=rng.randint(1,6);s=max(s,(K+7)//8) # cap recursion depth for finite tests
        A=[(rng.randrange(K),rng.randrange(K),rng.randrange(-4,5))for _ in range(rng.randrange(K*K+1))];B=[(rng.randrange(K),rng.randrange(K),rng.randrange(-4,5))for _ in range(rng.randrange(K*K+1))]
        M=[(rng.randrange(K),rng.randrange(K))for _ in range(rng.randrange(K*K+1))]
        for pr in (False,True):assert stream(A,B,K,s,M,pr)==naive(A,B,K,M,pr);checked+=len(M)
    qtot=0;cases=0
    for n in range(1,8):
        for a in product(range(3),repeat=n):
            for b in (1,max(1,n//2),n):
                qtot+=batch(a,b,2,2);cases+=1
    for _ in range(200):
        n=rng.randint(1,35);a=[rng.randrange(-10,11)for _ in range(n)];qtot+=batch(a,rng.randint(2,max(2,n)),rng.randint(1,n),rng.randint(3,6));cases+=1
    print('digit suffix identities',suff,'; masked product entries',checked,'; range inversion cases',cases,'queries',qtot,'all pass')
if __name__=='__main__':main()
