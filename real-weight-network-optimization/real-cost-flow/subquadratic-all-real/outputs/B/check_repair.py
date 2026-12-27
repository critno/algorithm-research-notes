"""Small exact tests for 02,03. Run from the workspace with python -B outputs/B/check_repair.py."""
from collections import Counter
from random import Random
from check_split import minflow, net, reach

log=Counter()
inf=float("inf") # Symbol used in the ordering only.

def price(n,E,c,A=(),eps=0):
    arcs=[(u,v,w+eps) for (u,v),w in zip(E,c)]
    arcs += [(E[j][1],E[j][0],eps-c[j]) for j in A]
    p=[0]*n
    for _ in range(n):
        done=True
        for u,v,w in arcs:
            if p[u]-p[v]>w:
                p[v]=p[u]-w;done=False
        if done:return p

def forest(n,E,c):
    g=[None]*n;cc=[None]*n;adj=[[] for _ in g]
    for (u,v),w in zip(E,c):
        adj[u].append((v,w));adj[v].append((u,-w))
    for i in range(n):
        if g[i]!=None:continue
        todo=[i];g[i]=0;cc[i]=i
        while todo:
            u=todo.pop()
            for v,w in adj[u]:
                if g[v]==None:g[v]=g[u]-w;cc[v]=i;todo.append(v)
    return g,cc

def scores(n,E,f,r,tol):
    # Z from threshold SCC. Infinite on forward cycles.
    J=[i for i,w in enumerate(r) if w<=tol]
    Z=[0]*len(E)
    for W in [inf]+sorted({f[i] for i in J if f[i]},reverse=True):
        R=reach(n,[E[i] for i in J]+[E[i][::-1] for i in J if f[i]>=W])
        for i in J:
            if E[i][::-1] in R:Z[i]=max(Z[i],W)
    return Z

def certify(n,E,b,c,A,d,e):
    log["tests"]+=1
    I=sorted(A);F=[E[i] for i in I];h,_=minflow(n,F,b)
    if sum(abs(v-w) for v,w in zip(b,net(n,F,h)))>2*N*d:
        log["flow reject"]+=1;return
    p=price(n,E,c,A,e)
    if p==None:log["price reject"]+=1;return
    f=[0]*len(E)
    for i,y in zip(I,h):f[i]=y
    r=[0 if i in A else max(0,c[i]-p[u]+p[v]) for i,(u,v) in enumerate(E)]
    Z=scores(n,E,f,r,N*e)
    return {i for i,z in enumerate(Z) if z>N*d}

def internal(n,E,b,c,eps):
    h,_=minflow(n,E,b)
    b0=net(n,E,h);J=list(range(len(E)))
    den=N**20
    while True:
        F=[E[i] for i in J];w=[c[i] for i in J];g,_=forest(n,F,w)
        d=[a-g[u]+g[v] for (u,v),a in zip(F,w)]
        D=max([0]+list(map(abs,d)))
        if D==0:
            z,_=minflow(n,F,b0);cc=[v*den for v in c];break
        q=[-((-a*den)//D) for a in d]
        z,r=minflow(n,F,b0,q)
        if D<=eps*den:
            cc=[v*den for v in c]
            for i,y,a in zip(J,q,d):cc[i]+=D*y-a*den
            break
        J=[i for i,y in zip(J,r) if y<=2*N]
        log["I filters"]+=1
    assert net(n,F,z)==b0
    f=[0]*len(E)
    for i,y in zip(J,z):f[i]=y
    p=price(n,E,cc,[i for i,a in enumerate(f) if a])
    assert p!=None and all(0<=v-w*den<=eps*den for w,v in zip(c,cc))
    r=[a-p[u]+p[v] for (u,v),a in zip(E,cc)]
    return scores(n,E,f,r,N*eps*den)

def projected(n,E,b,c,C,eps):
    J=[i for i in range(len(E)) if i not in C]
    g,cc=forest(n,[E[i] for i in C],[c[i] for i in C])
    bp=[0]*n
    for v,y in enumerate(b):bp[cc[v]]+=y
    S=sum(max(y,0) for y in bp)
    H=[(cc[E[i][0]],cc[E[i][1]]) for i in J]
    w=[c[i]-g[E[i][0]]+g[E[i][1]]+2*N**4*eps for i in J]
    if price(n,H,w)==None:return S,None
    h,_=minflow(n,H,bp)
    assert max(h+[0])<=S and net(n,H,h)==bp
    v=[y*N**40//S if S else 0 for y in h]
    f,r=minflow(n,H,net(n,H,v),w)
    Z=scores(n,H,f,r,4*N**5*eps)
    U=set(C)
    for i,z in zip(J,Z):
        if z==inf or (S and z>N):U.add(i)
        if z==inf:log["unbounded Z"]+=1
    # S/N^37 is a rational, so scale all original balances by N^37.
    Q=certify(n,E,[y*N**37 for y in b],c,U,S,N**8*eps)
    return S,Q

def repair(n,E,b,c,A,d,e,x,r):
    def inside(W,eps,cut):
        return all(r[i]<=eps if i in W else x[i]<=cut for i in range(len(E)))
    D=lambda W:max([0]+[v for i,v in enumerate(x) if i not in W])
    k=sum(v>d and i not in A for i,v in enumerate(x))
    log["both errors"]+=int(k>0 and any(r[i]>e for i in A))
    W=set(A)
    for step in range(2*k+1):
        eps=N**(12*step)*e
        assert all(r[i]<=eps for i in W-A)
        I=sorted(W)
        def getZ(t):
            s=internal(n,[E[i] for i in I],b,[c[i] for i in I],t)
            return dict(zip(I,s))
        if step & (step-1)==0:
            Z=getZ(e)
            T={i for i in I if Z[i]>2*N*d}
            V=certify(n,E,b,c,T,N**4*d,N**3*e)
            if V!=None:
                assert inside(V,N**8*e,N**8*d)
                log["completed"]+=1
                log["max stages"]=max(step,log["max stages"])
                return V
            assert D(W)>d
        Z=getZ(eps);I.sort(key=lambda j:-Z[j])
        true_j=sum(Z[i]>2*N*D(W) for i in I)
        assert inside(set(I[:true_j]),N**3*eps,N**4*D(W))
        lo=-1;hi=len(I)+1
        while hi-lo>1:
            mid=(lo+hi)//2
            S,Q=projected(n,E,b,c,I[:mid],eps)
            log["probes"]+=1
            if Q==None:
                assert mid>true_j
                hi=mid
            else:
                assert D(Q)*N**33<=S and all(r[i]<=N**12*eps for i in Q)
                lo=mid;add=Q
        assert lo>=true_j and D(W|add)*N**28<=D(W)
        W|=add
        log["stages"]+=1
    raise AssertionError

def grid(n,E,b,c,x,r):
    base=N**8;t=u=3
    A=set(range(len(E)));P={(0,j):set() for j in range(u+1)}
    P.update({(i,0):set(A) for i in range(1,t+1)})
    counts=Counter()
    for i in range(1,t+1):
        for j in range(1,u+1):
            d=base**((t-i-1)*u+j-1) if i<t else 0
            e=base**((u-j-1)*t+i-1) if j<u else 0
            top=P[i-1,j];left=P[i,j-1]
            W=top | (left-P[i-1,j-1])
            for z in A:
                if (z not in W and x[z]>d) or (z in W and r[z]>e):counts[z]+=1
            H=repair(n,E,b,c,W,d,e,x,r)
            V=P[i,j]=top|(left&H)
            assert top<=V<=left and all(r[z]<=base*e if z in V else x[z]<=base*d for z in A)
    assert max([0]+list(counts.values()))<=2
    log["grids"]+=1

if __name__ == '__main__':
    rng=Random(4237)
    for step in range(1200):
        n=rng.randint(3,8)
        E=[(j,j+1) for j in range(n-1)]
        E+=[(rng.randrange(n),rng.randrange(n)) for _ in range(rng.randint(4,n+3))]
        N=64+n+len(E)
        values=[0,0,1,2,N**17,N**50,N**100,N**170]
        x=[rng.choice(values) if u<v else 0 for u,v in E]
        r=[rng.choice(values) if y==0 else 0 for y in x]
        p=[rng.randint(-25,25) for _ in range(n)]
        c=[p[u]-p[v]+z for (u,v),z in zip(E,r)]
        b=net(n,E,x)
        A={i for i in range(len(E)) if rng.getrandbits(1)}
        d=rng.choice([0,1,N**11]);e=rng.choice([0,1,N**11])
        repair(n,E,b,c,A,d,e,x,r)
        if step%3==0:grid(n,E,b,c,x,r)
    print(dict(log))
