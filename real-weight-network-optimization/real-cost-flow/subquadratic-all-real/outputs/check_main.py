"""Small exact end-to-end checks of MAIN.md. Run python -B outputs/check_main.py.
Uses short-path augmentation, explicit sets, and lists, not the fast backends.
No optimum vector is supplied to either the outer or the inner solver.
"""
from collections import Counter
from fractions import Fraction as Fr
from pathlib import Path
import sys
from random import Random
base=Path(__file__).resolve().parent
for sub in ["B","D","review"]:
    sys.path.insert(0,str(base/sub))
from check_split import minflow,net,reach
from check_repair import price,scores
from check_audit import fit
from check_additive import projected, recover, N
from check_grid_audit import run_grid
stats=Counter()
inf=float('inf')

def heavy(n,F,b,c,d,e,k):
    q,tau=fit(n,F,c,k)
    red=[w-q[u]+q[v] for (u,v),w in zip(F,c)]
    xi=tau+e
    ids=[i for i,w in enumerate(red) if abs(w)>tau]
    zero=[i for i,w in enumerate(red) if abs(w)<=tau]
    H=[F[i] for i in zero]
    T=set(sorted(range(n),key=lambda i:-abs(b[i]))[:2*k])
    for i in ids:T.update(F[i])
    R=reach(n,H,k)
    E=[F[i] for i in ids]+sorted((u,v) for u,v in R if u!=v and u in T and v in T)
    h,_=minflow(n,E,[v if i in T else 0 for i,v in enumerate(b)])
    w=[red[i]+e for i in ids]+[N*xi]*(len(E)-len(ids))
    f,r=minflow(n,E,net(n,E,h),w)
    Z=scores(n,E,f,r,2*N*N*xi)
    order=sorted(range(len(E)),key=lambda i:-Z[i])
    left,right=-1,len(E)+1
    while right-left>1:
        j=(left+right)//2
        prefix=order[:j]
        J={ids[i] for i in prefix if i<len(ids)}
        balance=net(n,[E[i] for i in prefix if i>=len(ids)],[1]*j)
        f0,_=minflow(n,H,balance)
        assert net(n,H,f0)==balance
        C=reach(n,H+[a[::-1] for a,y in zip(H,f0) if y])
        J.update(i for i in zero if F[i][::-1] in C)
        y=price(n,F,c,J,N**11*xi)
        if y is None:right=j
        else:left=j;keep=sorted(J);p=y
    assert left>=0
    h,_=minflow(n,[F[i] for i in keep],b)
    y=[0]*len(F)
    for i,v in zip(keep,h):y[i]=v
    D=d+sum(abs(a-z) for a,z in zip(b,net(n,F,y)))
    rr=[0 if i in keep else max(0,c[i]-p[u]+p[v]) for i,(u,v) in enumerate(F)]
    Q={i for i,v in enumerate(scores(n,F,y,rr,N**13*xi)) if v>D}
    X,Y=N**2*D,N**15*xi
    for _ in range(2):Q,X,Y=recover(n,F,b,c,d,e,Q,X,Y,420)
    stats['heavy']+=1
    return Q,X,Y

def small(n,F,b,c,d,e,keys,start):
    B=(N**20*d,N**20*e)
    def power(row,i):return sum(w for v,w in row[i] if v>B[i])
    A={j for j,row in enumerate(keys) if power(row,0)>=power(row,1)}
    trial=min(start,4*len(F))
    last=None
    while True:
        P,cert=run_grid(n,F,b,c,d,e,A,trial)
        if not any(cert):break
        assert trial<4*len(F)
        axis=int(not cert[0])
        last=(axis,[lo for lo,_ in cert[axis]])
        trial=min(2*trial,4*len(F))
        stats['doublings']+=1
    for j,row in enumerate(keys):
        side=int(j not in P)
        row[1-side][:]=[(v,w) for v,w in row[1-side] if v<=B[1-side]]
        if (j in A)!=(j in P):
            row[side][:]=[(v,2*w if v>B[side] else w) for v,w in row[side]]
        if last:row[last[0]].extend((v,1) for v in last[1])
    stats['small']+=1
    return P,*B

def solve(n,F,b,c,k,cutoff,start=4):
    """Input feasible, no negative cycle. Use extra parameter choices for stress tests."""
    m=len(F)
    keys=[[[],[]] for _ in F]
    t=2*((m+k-1)//k)
    prev=[(set(),inf,0) for _ in range(t+1)]
    for i in range(t):
        cur=[(set(range(m)),0,inf)]
        for j in range(1,t+1):
            L,XL,YL=cur[-1];T,XT,YT=prev[j]
            assert T<=L
            U=sorted(L-T)
            if U:
                H,a,w=projected(n,F,b,c,T,U)
                args=(n,H,a,w,2*N*XL,4*N*YT)
                if len(U)>cutoff:
                    V,X,Y=heavy(*args,k)
                else:
                    V,X,Y=small(*args,[keys[z] for z in U],start)
                P=T|{U[z] for z in V}
                cur.append((P,min(XT,max(XL,X)),min(YL,max(YT,Y))))
            else:cur.append((T,XL,YT))
        prev=cur
    P,X,Y=prev[-1]
    assert X==Y==0
    h,_=minflow(n,[F[j] for j in P],b)
    x=[0]*m
    for j,v in zip(P,h):x[j]=v
    p=price(n,F,c,P)
    assert p is not None and net(n,F,x)==b
    val=sum(a*w for a,w in zip(c,x))
    assert val==sum(u*v for u,v in zip(b,p))
    assert all(p[u]-p[v]<=a and (not y or p[u]-p[v]==a)
               for (u,v),y,a in zip(F,x,c))
    stats['solved']+=1
    return x,p

def box(rng):
    n=rng.randrange(2,7);m=rng.randrange(2,10)
    F=[(rng.randrange(n),rng.randrange(n)) for _ in range(m)]
    costs=[Fr(rng.randint(-21,21),rng.randint(1,7)) for _ in F]
    lower=[Fr(rng.randint(-8,6),rng.randint(1,6)) for _ in F]
    width=[Fr(rng.randint(1,9),rng.randint(1,5)) for _ in F]
    y=[a+u*Fr(rng.randint(0,4),4) for a,u in zip(lower,width)]
    b=net(n,F,y)
    beta=[a-z for a,z in zip(b,net(n,F,lower))]+[-u for u in width]
    H=[];w=[]
    for i,(u,v) in enumerate(F):
        beta[v]+=width[i];H.extend([(u,n+i),(v,n+i)]);w.extend([costs[i],0])
    k=rng.choice([1,2,3])
    cutoff=rng.choice([3,7,10,18])
    x,p=solve(n+m,H,beta,w,k,cutoff)
    out=[a+v for a,v in zip(lower,x[::2])]
    assert net(n,F,out)==b
    for i,(u,v) in enumerate(F):
        z=costs[i]-p[u]+p[v]
        assert lower[i]<=out[i]<=lower[i]+width[i]
        if z>0:assert out[i]==lower[i]
        if z<0:assert out[i]==lower[i]+width[i]
    ref,_=minflow(n+m,H,beta,w)
    assert sum((u-v)*a for u,v,a in zip(ref,x,w))==0
    stats['boxes']+=1

if __name__=='__main__':
    rng=Random(261206927)
    for _ in range(96):box(rng)
    for k in [7,10]:
        F=[(i,i+1) for i in range(k)]+[(i,i) for i in range(k)]
        b=net(k+1,F,[1]*k+[0]*k)
        c=[0]*k+[N**(1550*j) for j in range(k)]
        solve(k+1,F,b,c,2,3*k)
        stats['separated tests']+=1
    print(dict(stats))
