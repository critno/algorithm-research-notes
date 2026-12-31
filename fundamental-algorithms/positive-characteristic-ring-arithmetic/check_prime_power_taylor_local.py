"""Exact finite regression for local Pascal layers and rank collection over Z/p^r.
Dense local matrices only for tests. The fast tensor subroutine is a proved dependency,
not implemented or benchmarked here. All matrices are integer modular matrices.
"""
import numpy as np
import random, math
from dataclasses import dataclass
from itertools import count


def pmul(a,b,mod):
    z=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):z[i+j]=(z[i+j]+x*y)%mod
    return z

def small_pascal(p,mod,shift=1):
    return np.array([[math.comb(j,i)*pow(shift,j-i,mod)%mod if i<=j else 0 for j in range(p)] for i in range(p)],dtype=np.int64)

def scol(p,r,j,u):
    m=p**r;A=[0]+[math.comb(p,s)//p for s in range(1,p)]
    B=[math.comb(j,s) for s in range(j+1)]; Aq=[1];out={}
    for q in range(min(u,r-1)+1):
        v=pmul(B,Aq,m);c=(p**q*math.comb(u,q))%m
        if c:
            for e,b in enumerate(v):
                t=p*(u-q)+e;out[t]=(out.get(t,0)+c*b)%m
        Aq=pmul(Aq,A,m)
    return {k:v for k,v in out.items() if v}

def test_locality(rng):
    t=0
    for p in [2,3,5,7]:
        for r in [1,2,3,4,5,6]:
            z=p**(r-1)
            for _ in range(30):
                # low or high around a borrow boundary, many remote digits
                u0=rng.choice([rng.randrange(z),0,min(z-1,r-1),z-1]);u=rng.randrange(1000)*z+u0;j=rng.randrange(p)
                loc=scol(p,r,j,u0);actual=scol(p,r,j,u)
                assert actual=={k+p*(u-u0):v for k,v in loc.items()},(p,r,j,u,u0)
                t+=1
    return t


def inv_near(M,mod,p,rank,r):
    I=np.eye(M.shape[0],dtype=np.int64);X=(M-I)%mod
    assert np.all(X%(p**rank)==0)
    term=I.copy();out=I.copy()
    for _ in range(1,r):term=(term@(-X))%mod;out=(out+term)%mod
    assert np.array_equal((M@out)%mod,I)
    return out

@dataclass(eq=False)
class Gate:
    l:int;h:int;M:object;rank:int
    @property
    def end(self):return self.l+self.h

def embed(g,l,h,p):
    assert l<=g.l<=g.end<=l+h
    return np.kron(np.eye(p**(l+h-g.end),dtype=np.int64),np.kron(g.M,np.eye(p**(g.l-l),dtype=np.int64)))

def comm(A,B,p,r):
    rank=A.rank+B.rank
    if A.end<=B.l or B.end<=A.l:return None
    l=min(A.l,B.l);h=max(A.end,B.end)-l;mod=p**r
    X=embed(A,l,h,p);Y=embed(B,l,h,p);I=np.eye(X.shape[0],dtype=np.int64)
    if rank>=r:
        assert np.array_equal((X@Y)%mod,(Y@X)%mod)
        return None
    Xi=inv_near(X,mod,p,A.rank,r);Yi=inv_near(Y,mod,p,B.rank,r)
    C=((((Xi@Yi)%mod)@X%mod)@Y)%mod
    assert np.array_equal((X@Y)%mod,((Y@X)%mod@C)%mod)
    assert np.all((C-I)%(p**rank)==0)
    if np.array_equal(C,I):return None
    return Gate(l,h,C,rank)

def layers_collect(gates,p,r,k):
    W=gates[:];pos=0;layers=[];made=0;swaps=0
    for a in range(1,r):
        wanted=[g for g in W[pos:] if g.rank==a]
        # Greedily color intervals by starts; each color's gates are disjoint.
        color=[];ends=[]
        for g in sorted(wanted,key=lambda q:q.l):
            for i,e in enumerate(ends):
                if e<=g.l:break
            else:i=len(ends);ends.append(-1);color.append([])
            color[i].append(g);ends[i]=g.end
        for group in color:
            for j,B in enumerate(group):
                i=W.index(B)
                while i>pos:
                    A=W[i-1];assert A.rank>=a
                    C=comm(A,B,p,r);swaps+=1
                    if C is None: W[i-1:i+1]=[B,A]
                    else:W[i-1:i+1]=[B,A,C];made+=1
                    i-=1
                pos+=1
            layers.append(group)
        assert all(g.rank>a for g in W[pos:])
    assert pos==len(W)
    return W,layers,made,swaps

def apply_gate(v,g,p,m):
    dim=p**g.h;stride=p**g.l
    arr=v.reshape(-1,dim,stride)
    return (np.einsum('ij,bjk->bik',g.M,arr,optimize=True)%m).reshape(-1)

def directshift(v,x,m):
    y=np.zeros(len(v),dtype=np.int64)
    for a in reversed(v):
        y[1:]=(x*y[1:]+y[:-1])%m;y[0]=(x*y[0]+a)%m
    return y

def construct(p,r,k):
    m=p**r;S=[];main=[];G=[]
    P=small_pascal(p,m);Pi=small_pascal(p,m,-1)
    for i in range(k):
        h=min(r,k-i);dim=p**h
        M=np.zeros((dim,dim),dtype=np.int64)
        for a in range(dim):
            u,j=divmod(a,p)
            for b,v in scol(p,r,j,u).items(): assert 0<=b<dim;M[b,a]=v
        S.append(Gate(i,h,M,0));main.append(Gate(i,1,P,0))
        PloInv=np.kron(np.eye(p**(h-1),dtype=np.int64),Pi)
        X=(PloInv@M)%m;I=np.eye(dim,dtype=np.int64)
        assert np.all((X-I)%p==0)
        Phigh=np.array([[1]],dtype=np.int64);PhighInv=Phigh.copy()
        for j in range(h-1):Phigh=np.kron(P,Phigh)%m;PhighInv=np.kron(Pi,PhighInv)%m
        Phigh=np.kron(Phigh,np.eye(p,dtype=np.int64));PhighInv=np.kron(PhighInv,np.eye(p,dtype=np.int64))
        X=(PhighInv@X%m@Phigh)%m
        assert np.all((X-I)%p==0)
        if not np.array_equal(X,I):G.append(Gate(i,h,X,1))
    W,layers,made,swaps=layers_collect(G,p,r,k)
    return S,main,G,W,layers,made,swaps

def pairmul(a,b,shift,m):
    # central quadratic unit y^2=shift*y-1
    return ((a[0]*b[0]-a[1]*b[1])%m,(a[0]*b[1]+a[1]*b[0]+shift*a[1]*b[1])%m)

def tunit(v,u,ui,shift,p,m,plan):
    def scale(v,a):
        b=(1,0);out=[]
        for q in v:out.append(pairmul(q,b,shift,m));b=pairmul(a,b,shift,m)
        return out
    v=scale(v,u);vs=[]
    for i in [0,1]:vs.append(apply_plan(np.array([a[i] for a in v],dtype=np.int64),p,m,plan))
    return scale(list(zip(*vs)),ui)

def apply_plan(v,p,m,plan):
    S,main,G,W,layers,*_=plan
    for g in reversed(W):v=apply_gate(v,g,p,m)
    for g in reversed(main):v=apply_gate(v,g,p,m)
    return v

def stress_collection(rng):
    cases=0;gens=0;swaps=0;maxlayers=0
    for p,r,k,L in [(2,3,12,2),(2,4,11,2),(2,5,9,2),(2,6,8,2),(2,4,9,3),(3,3,7,2)]:
        m=p**r;N=p**k
        if N>2000000: continue
        for rep in range(4):
            W=[]
            for i in range(k):
                h=min(L,k-i);dim=p**h
                d=np.array([[rng.randrange(m) for _ in range(dim)] for _ in range(dim)],dtype=np.int64)
                rank=rng.choice([1,1,1,min(2,r-1)]);M=(np.eye(dim,dtype=np.int64)+(p**rank)*d)%m
                W.append(Gate(i,h,M,rank))
            if rep%2:rng.shuffle(W)
            V,ly,made,sw=layers_collect(W,p,r,k)
            v=np.array([rng.randrange(m) for _ in range(N)],dtype=np.int64)
            a=v.copy();b=v.copy()
            for g in reversed(W):a=apply_gate(a,g,p,m)
            for g in reversed(V):b=apply_gate(b,g,p,m)
            assert np.array_equal(a,b),(p,r,k,rep)
            for layer in ly:
                for i,g in enumerate(layer):
                    for h in layer[:i]:assert g.end<=h.l or h.end<=g.l
            assert all(g.h<=g.rank*L for g in V)
            cases+=1;gens+=made;swaps+=sw;maxlayers=max(maxlayers,len(ly))
    print('Random local nilpotent circuits:',cases,'new commutators:',gens,'swaps:',swaps,'max layers:',maxlayers)

def main():
    rng=random.Random(20261231);print('Locality formula beyond window: cases',test_locality(rng))
    cases=0;quads=0;totalnew=0;totalswaps=0;maxlayers=0
    for p,r,kk in [(2,1,12),(2,2,12),(2,3,11),(2,4,8),(3,1,7),(3,2,7),(3,3,5),(5,2,4)]:
        m=p**r
        for k in [1,2,max(3,kk//2),kk]:
            N=p**k;plan=construct(p,r,k);S,main,G,W,layers,made,swaps=plan
            totalnew+=made;totalswaps+=swaps;maxlayers=max(maxlayers,len(layers))
            for rep in range(3):
                v=np.array([rng.randrange(m) for _ in range(N)],dtype=np.int64)
                a=v.copy()
                for g in reversed(S):a=apply_gate(a,g,p,m)
                ref=directshift(v,1,m);assert np.array_equal(a,ref),(p,r,k,'S')
                assert np.array_equal(apply_plan(v,p,m,plan),ref),(p,r,k,'collection')
                if N<=256:
                    for shift in [0,p%m,1,(m-1)]:
                        y=(0,1);yi=(shift,m-1);assert pairmul(y,yi,shift,m)==(1,0)
                        u=list(zip(v.tolist(),[0]*N));u=tunit(u,y,yi,shift,p,m,plan);u=tunit(u,yi,y,shift,p,m,plan)
                        u0,u1=zip(*u);assert np.array_equal(np.array(u0),directshift(v,shift,m));assert not any(u1);quads+=1
                cases+=1
    print('Full Pascal products tested:',cases,'quadratic nonunit shift tests:',quads)
    print('Actual local commutators created:',totalnew,'adjacent swaps executed:',totalswaps,'max layers:',maxlayers)
    stress_collection(rng)
    print('PASS (exact arithmetic/local schedule, not fast tensor timing)')
if __name__=='__main__':main()
