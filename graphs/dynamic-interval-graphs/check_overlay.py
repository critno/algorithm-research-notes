"""Random finite verification of the optimized periodic temporal overlay and adjoint cover.
The complete dynamic structure is NOT implemented here.
"""
from random import Random
from bisect import bisect_left
from local_check import P, EMPTY_SHIFT, ext, support, val, lab, cover_erase

def tab(A,B,b):return [ext(A,B,x,b) for x in range(P)]
def point(F,x):
    k,j=divmod(x,P)
    return F[j]+k*P
def first(F,y):
    # normalize to F(0)< y' <= F(0)+P; first point in [1,P]
    k=(y-F[0]-1)//P
    yy=y-k*P
    j=bisect_left(F+[F[0]+P],yy)
    assert 1<=j<=P
    return j+k*P
def sample(F,K):
    s={}
    for y in K:
        u=first(F,y);k,rr=divmod(u,P)
        v=y-k*P
        s[rr]=max(s.get(rr,-10**12),v)
    return s
def aggregate(samples,x):
    k,x=divmod(x,P)
    pairs=[(u,v) for S in samples for u,v in S.items()]
    z=x-EMPTY_SHIFT
    z=max([z]+[v for u,v in pairs if u<=x]+[v-P for u,v in pairs])
    return z+k*P

def check_overlay():
    rng=Random(20261227)
    comparisons=adjoints=repair_probes=0
    for _ in range(450):
        tickets=rng.sample(range(1,P),2*rng.randrange(1,15))
        X=[tuple(sorted(tickets[i:i+2])) for i in range(0,len(tickets),2)]
        a,b=0,P;m=P//2
        weights={e:rng.randrange(1,6) for e in X}
        prev=[];samples=[]
        for step in range(1,6):
            cur=[e for e in X if weights[e]<=step]
            A=[e for e in cur if e[0]<m]; B=[e for e in cur if e[0]>=m]
            Ao=[e for e in prev if e[0]<m];Bo=[e for e in prev if e[0]>=m]
            F=tab(A,B,b)
            H={r for _,r in A}-{r for _,r in Ao}
            K=support(B,Bo,m,b)|{lab(val(A,B,p,b)) for p in H}
            samples.append(sample(F,K))
            for x in range(-P,2*P):
                assert aggregate(samples,x)==point(F,x),(X,step,x,F,samples)
                comparisons+=1
            prev=cur
        A=[e for e in X if e[0]<m];B=[e for e in X if e[0]>=m]
        F=tab(A,B,b)
        for e in X:
            E=cover_erase(A,B,e,b)
            Fn=tab([i for i in A if i!=e],[i for i in B if i!=e],b)
            G={lab(first(F,y)) for y in E if point(F,first(F,y))==y}
            for y in range(-P,2*P):
                g=first(F,y);gn=first(Fn,y)
                assert gn>=g and (g==gn or lab(g) in G),(X,e,y,G,g,gn)
                adjoints+=1
            # sample repair on arbitrary domain, including deletions and additions.
            A0={x for x in range(P) if rng.randrange(3)==0}
            A1={x for x in A0 if rng.randrange(5)!=0}|{x for x in range(P) if rng.randrange(7)==0}
            I={lab(point(F,x)) for x in A0}
            J={lab(point(Fn,x)) for x in A1}
            gains=J-I;losses=I-J
            deleted=A0-A1;added=A1-A0
            assert len(losses)<=len(E)+len(deleted)
            n=0;interiors=set()
            for y in E:
                l=first(F,y);r=first(F,y+1)-1
                if l>r:continue
                vals=sorted({point(Fn,x) for x in range(l,r+1) if lab(x) in A1})
                n+=len(vals)+1
                for z in vals[1:-1]:
                    assert lab(z) not in interiors
                    interiors.add(lab(z))
                    assert lab(z) in gains or lab(z) in E or lab(z) in {lab(point(F,x)) for x in deleted}
            assert n<=len(gains)+4*len(E)+len(deleted),(X,e,n,E,gains,deleted)
            repair_probes+=1
    print(f"PASS {comparisons} aggregate overlay probes, {adjoints} adjoint motion probes, {repair_probes} signed plateau repairs")
if __name__=='__main__':check_overlay()
