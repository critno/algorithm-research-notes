"""Exact small tests for 04 and 05."""
from fractions import Fraction
from random import Random
from collections import Counter
from check_repair import price,forest,scores
from check_split import minflow,net,reach

N=96
stats=Counter()
rng=Random(654321)
def local(n,F,b,c,x,r,p,d,e,k,M,fit=None):
    m=len(F)
    def X(I):return max([0]+[v for i,v in enumerate(x) if i not in I])
    def Y(I):return max([0]+[r[i] for i in I])
    assert sum(abs(z-w) for z,w in zip(b,net(n,F,x)))<=d
    assert all(abs(c[i]-p[u]+p[v]-r[i])<=e for i,(u,v) in enumerate(F))
    a,z=(sorted(vs+[0]*(k+1),reverse=True)[k] for vs in [x,r])
    if fit is None:
        # In the stand-alone test the fitting step can be seeded from the witness.
        q=[v+rng.randint(-1,1)*z for v in p]
        y=[w-q[u]+q[v] for (u,v),w in zip(F,c)]
        tau=N*(z+e) if rng.getrandbits(1) else 0
    else:
        q,tau=fit(n,F,c,k)
        y=[w-q[u]+q[v] for (u,v),w in zip(F,c)]
        assert tau <= 6*n*n*(z+e)
        assert sum(abs(w)>tau for w in y)<=k*k+k
    ep=tau+e
    A=[j for j,w in enumerate(y) if abs(w)>tau]
    Z=[j for j in range(m) if j not in A]
    zero=[F[j] for j in Z]
    T=set(sorted(range(n),key=lambda i:-abs(b[i]))[:2*k])
    for j in A:T.update(F[j])
    L=[(u,v) for u,v in sorted(reach(n,zero,k)) if u in T and v in T and u!=v]
    H=[F[j] for j in A]+L
    w=[y[j]+e for j in A]+[N*ep]*len(L)
    h,_=minflow(n,H,[t if i in T else 0 for i,t in enumerate(b)])
    f,rr=minflow(n,H,net(n,H,h),w)
    score=scores(n,H,f,rr,2*N*N*ep)
    order=sorted(range(len(H)),key=lambda i:-score[i])

    def support(s):
        J=order[:s]
        R={A[j] for j in J if j<len(A)}
        b0=net(n,[H[j] for j in J if j>=len(A)],[1]*s)
        h,_=minflow(n,zero,b0)
        assert net(n,zero,h)==b0
        U=reach(n,zero+[a[::-1] for a,v in zip(zero,h) if v])
        R.update(i for i in Z if F[i][::-1] in U)
        return R
    lo=-1;hi=len(order)+1
    while hi-lo>1:
        j=(hi+lo)//2;R=support(j)
        u=price(n,F,c,R,N**11*ep)
        if u==None:hi=j
        else:lo=j;g=u;J=R
    assert lo>=0 and X(J)<=N**9*(a+d)
    h,_=minflow(n,[F[j] for j in J],b)
    f=[0]*m
    for j,v in zip(J,h):f[j]=v
    D=sum(abs(v-w) for v,w in zip(net(n,F,f),b))+d
    assert D<=N**11*(a+d)
    rr=[0 if i in J else max(0,c[i]-g[u]+g[v]) for i,(u,v) in enumerate(F)]
    Q={i for i,t in enumerate(scores(n,F,f,rr,N**13*ep)) if t>D}
    assert X(Q)<=N**13*(a+d) and Y(Q)<=N**15*ep
    g,cc=forest(n,[F[j] for j in Q],[c[j] for j in Q])
    J=[i for i in range(m) if i not in Q]
    H=[(cc[F[i][0]],cc[F[i][1]]) for i in J]
    bb=[0]*n
    for v,a0 in enumerate(b):bb[cc[v]]+=a0
    h,_=minflow(n,H,bb)
    S=sum(max(0,y0) for y0 in net(n,H,h))
    assert max(h+[0])<=S<=N**15*(a+d)
    den=N**(M+60)
    rho=Fraction(S,den)
    v=[u*den//S if S else 0 for u in h]
    f,rr=minflow(n,H,net(n,H,v),[c[i]-g[F[i][0]]+g[F[i][1]]+N**18*ep for i in J])
    cut=2*d+N*rho
    W=set(Q)
    for i,t in zip(J,scores(n,H,f,rr,N**20*ep)):
        if t==float('inf') or t*rho>cut:W.add(i)
    xu=N**2*cut
    assert X(W)<=xu and Y(W)<=N**22*ep

    J=list(W);H=[F[i] for i in J];w=[c[i]+e for i in J]
    g,_=forest(n,H,w)
    y=[t-g[u]+g[v] for (u,v),t in zip(H,w)]
    D=max([0]+[abs(t) for t in y])
    assert D<=N**24*ep
    sig=Fraction(D,den)
    h,_=minflow(n,H,b)
    f,rr=minflow(n,H,net(n,H,h),[-((-t*den)//D) if D else 0 for t in y])
    cut=2*(d+2*N*xu)
    P={i for i,t in zip(J,scores(n,H,f,rr,N*(2*e+sig)/sig if D else 0)) if t>cut}
    Dx=2*N*N*(d+2*N*xu)
    Er=N**3*(2*e+sig)
    assert X(P)<=Dx<=max(N**20*d,Fraction(a,N**M))
    assert Y(P)<=Er<=max(N**20*e,Fraction(z,N**M))
    stats['local']+=1
    return P,Dx,Er

def grid(n,F,b,c,x,r,p,k,fit=None):
    m=len(F)
    t=2*((m+k-1)//k)+2 # m in place of the deliberately larger N
    U=set(range(m))
    P={(0,j):set() for j in range(t+1)}
    X={(0,j):float("inf") for j in range(t+1)}
    Y={(0,j):0 for j in range(t+1)}
    for i in range(1,t+1):
        P[i,0]=set(U);X[i,0]=0;Y[i,0]=float("inf")
        for j in range(1,t+1):
            T=P[i-1,j];L=P[i,j-1];J=list(L-T)
            if J:
                g,cc=forest(n,[F[l] for l in T],[c[l] for l in T])
                H=[(cc[F[l][0]],cc[F[l][1]]) for l in J]
                w=[c[l]-g[F[l][0]]+g[F[l][1]] for l in J]
                bb=[0]*n
                for v,y in enumerate(b):bb[cc[v]]+=y
                R,D,E=local(n,H,bb,w,[x[l] for l in J],[r[l] for l in J],
                            [p[v]-g[v] for v in range(n)],
                            2*N*X[i,j-1],2*N*Y[i-1,j],k,200,fit)
            else:R,D,E=set(),0,0
            P[i,j]=T|{J[l] for l in R}
            X[i,j]=min(X[i-1,j],max(D,X[i,j-1]))
            Y[i,j]=min(Y[i,j-1],max(E,Y[i-1,j]))
    assert X[t,t]==Y[t,t]==0 and all(r[l]==0 if l in P[t,t] else x[l]==0 for l in U)
    stats['grids']+=1

if __name__ == '__main__':
    for test in range(750):
        n=rng.randrange(3,8)
        m=rng.randrange(5,16)
        F=[(rng.randrange(n),rng.randrange(n)) for _ in range(m)]
        vals=[0,0,1,N**10,N**55,N**160,N**480]
        x=[rng.choice(vals) if rng.getrandbits(1) else 0 for _ in F]
        r=[0 if y else rng.choice(vals) for y in x]
        p=[rng.randrange(-20,21) for _ in range(n)]
        c=[t+p[u]-p[v] for (u,v),t in zip(F,r)]
        b=net(n,F,x)
        k=rng.randrange(1,5)
        if test%15==0:grid(n,F,b,c,x,r,p,k)
        d,e=[rng.choice(vals[:4]) for _ in range(2)]
        b[rng.randrange(n)]+=d
        c=[t+e*rng.randint(-1,1) for t in c]
        local(n,F,b,c,x,r,p,d,e,k,5)
    print(dict(stats))

