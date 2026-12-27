"""Finite checks of greedy transfer, restricted domains, lift/erasure/overlay supports.
No claim of a full sparse-map implementation; brute maps materialized here only.
"""
from random import Random
from collections import deque

P=64
FAIL=-(100*P)
EMPTY_SHIFT=103*P

def greedy(S,p,q,b):
    c=0
    while p<b:
        r=max([q]+[r for l,r in S if l<=p])
        if r<=p:
            return None
        p=r;c+=1
    return p,c,max([q]+[r for l,r in S])

def scan(S,p,q,b):
    c=0
    for l,r in sorted(S):
        if l>p:
            if q<l: return None
            p=q;c+=1
        q=max(q,r)
    if p<b:
        if q<b:return None
        p=q;c+=1
    return p,c,q

def split(S,a,b):
    m=(a+b)//2
    return [i for i in S if i[0]<m],[i for i in S if i[0]>=m]

def suffix_siblings(S,a,b,x):
    if b-a==1:return []
    L,R=split(S,a,b)
    m=(a+b)//2
    if x<m:
        return suffix_siblings(L,a,m,x)+[(L,R,m,b)]
    return suffix_siblings(R,m,b,x)

def local(A,B,p,b):
    assert p in {r for l,r in A}
    return greedy(B,p,max(r for l,r in A),b)

def fast(S,p,q,a,b):
    c=0
    if p>=b:return p,0,max([q]+[r for l,r in S])
    origin=None
    for _ in range(2):
        rr=max([q]+[r for l,r in S if l<=p])
        if rr<=p:return None
        p_old=p;p=rr;c+=1
        if p>=b:return p,c,max([q]+[r for l,r in S])
        cand=[I for I in S if I[0]<=p_old and I[1]==rr]
        if cand:
            origin=cand[0];break
        assert rr==q
    assert origin
    pend=p
    for A,B,m,end in suffix_siblings(S,a,b,origin[0]):
        assert p in {r for l,r in A}, (S,p,q,origin,A,B)
        assert max(r for l,r in A)>=pend
        z=local(A,B,p,end)
        if z is None:return None
        p,cc,pend=z;c+=cc
    assert p>=b
    assert pend==max([q]+[r for l,r in S])
    return p,c,pend

def val(A,B,p,b):
    z=local(A,B,p,b)
    return FAIL if z is None else z[0]-P*z[1]

def ext(A,B,x,b):
    D=sorted(r for l,r in A)
    if not D:return x-EMPTY_SHIFT
    turn,res=divmod(x,P)
    cand=[p for p in D if p<=res]
    if cand:
        return val(A,B,cand[-1],b)+turn*P
    return val(A,B,D[-1],b)+(turn-1)*P

def lab(v):return v%P

def continuation(S,p,b):
    z=greedy(S,p,p,b)
    return 0 if z is None else z[0]

def cover_erase(A,B,e,b):
    E=set()
    if e in A:
        E.add(lab(val(A,B,e[1],b)))
        if e[1]==max(r for l,r in A):
            E.add(continuation(B,e[1],b))
    else:
        E.add(continuation(B,e[1],b))
    return E

def support(new,old,a,b):
    if b-a==1:
        return {r for l,r in new if (l,r) not in old}
    L,R=split(new,a,b)
    Lo,Ro=split(old,a,b)
    m=(a+b)//2
    CL=support(L,Lo,a,m);CR=support(R,Ro,m,b)
    D={r for l,r in L}
    return CR|({0} if 0 in CL else set())|{lab(val(L,R,p,b)) for p in CL&D}

def all_checks():
    rng=Random(918123)
    transfers=erasures=temporal=graphs=0
    for _ in range(2500):
        tickets=rng.sample(range(1,P),2*rng.randrange(1,15))
        S=[tuple(sorted(tickets[i:i+2])) for i in range(0,len(tickets),2)]
        a,b=0,P
        # random spatial subblock; for transfer use arbitrary input/pending.
        depth=rng.randrange(0,5);w=P>>depth;a=w*rng.randrange(P//w);b=a+w
        X=[I for I in S if a<=I[0]<b]
        for _ in range(8):
            p=rng.randrange(P);q=rng.randrange(p,P)
            g=greedy(X,p,q,b)
            assert scan(X,p,q,b)==g,(X,p,q,b)
            assert fast(X,p,q,a,b)==g,(X,p,q,b)
            transfers+=1
        # Local lift and temporal comparison at a random parent.
        a,b=0,P
        depth=rng.randrange(0,5);w=P>>depth;a=w*rng.randrange(P//w);b=a+w
        X=[I for I in S if a<=I[0]<b]
        A,B=split(X,a,b)
        vals=[ext(A,B,x,b) for x in range(P+1)]
        assert vals==sorted(vals) and vals[-1]==vals[0]+P
        for e in X:
            E=cover_erase(A,B,e,b)
            Ar=[I for I in A if I!=e];Br=[I for I in B if I!=e]
            for x in range(P):
                old=ext(A,B,x,b);new=ext(Ar,Br,x,b)
                assert new<=old,(A,B,e,x,old,new)
                assert new==old or lab(old) in E,(A,B,e,x,old,new,E)
            erasures+=1
        Xo=[I for I in X if rng.randrange(2)]
        Ao,Bo=split(Xo,a,b)
        H={r for _,r in A}-{r for _,r in Ao}
        C=support(B,Bo,(a+b)//2,b)
        K=C|{lab(val(A,B,p,b)) for p in H}
        for x in range(P):
            old=ext(Ao,Bo,x,b);new=ext(A,B,x,b)
            assert new>=old,(A,B,Ao,Bo,x,old,new)
            assert new==old or lab(new) in K,(A,B,Ao,Bo,x,old,new,K)
        temporal+=1
        # graph-distance formula, independent BFS on the intersection graph.
        for i,(li,ri) in enumerate(S):
            d=[None]*len(S);d[i]=0;Q=deque([i])
            while Q:
                v=Q.popleft();l,r=S[v]
                for u,(ll,rr) in enumerate(S):
                    if d[u] is None and max(l,ll)<=min(r,rr):
                        d[u]=d[v]+1;Q.append(u)
            for j,(lj,rj) in enumerate(S):
                if i==j: ans=0
                elif max(li,lj)<=min(ri,rj):ans=1
                else:
                    x,y=(ri,lj) if ri<lj else (rj,li)
                    q=max([x]+[r for l,r in S if l<=x])
                    z=greedy([I for I in S if x<I[0]<y],x,q,y)
                    ans=None if z is None else z[1]+1
                assert ans==d[j],(S,i,j,ans,d[j])
                graphs+=1
    print(f"PASS {transfers} arbitrary transfers; {erasures} erasures with {P} input residues each; {temporal} temporal comparisons with all residues; {graphs} graph pairs")
if __name__=='__main__':all_checks()
