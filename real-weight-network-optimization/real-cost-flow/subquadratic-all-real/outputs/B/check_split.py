"""Integer checks of 01-split on small directed multigraphs, including cycles."""
from collections import Counter
from random import Random

def minflow(n, edges, b, costs=None):
    # Successive shortest paths with signed integer costs.
    S,T=n,n+1
    m=len(edges);E=list(edges);c=list(costs or [0]*m)
    cap=[1+sum(map(abs,b))]*m
    for v,x in enumerate(b):
        if x:
            E.append((S,v) if x>0 else (v,T));cap.append(abs(x));c.append(0)
    f=[0]*len(E)
    def residual():
        for i,(u,v) in enumerate(E):
            if f[i]<cap[i]:yield u,v,i,1,c[i]
            if f[i]:yield v,u,i,-1,-c[i]
    def bell(d):
        prev=[None]*len(d)
        for _ in d:
            change=0
            for u,v,i,s,w in residual():
                if max(u,v)<len(d) and d[u]!=None and (d[v]==None or d[v]>d[u]+w):
                    d[v]=d[u]+w;prev[v]=u,i,s;change=1
            if not change:return d,prev
        raise ValueError("negative cycle")
    while True:
        d,prev=bell([None]*n+[0,None])
        if d[T]==None:break
        v=T;route=[];step=sum(cap)
        while v!=S:
            u,i,s=prev[v];route.append((i,s));v=u
            step=min(step,cap[i]-f[i] if s==1 else f[i])
        for i,s in route:f[i]+=s*step
    d,_=bell([0]*n)
    r=[c[i]+d[u]-d[v] for i,(u,v) in enumerate(edges)]
    assert all(x>=0 for x in r) and all(x*y==0 for x,y in zip(r,f))
    return f[:m],r

def net(n,E,f):
    b=[0]*n
    for (u,v),x in zip(E,f):b[u]+=x;b[v]-=x
    return b

def reach(n,E,k=None):
    R={(v,v) for v in range(n)}
    for _ in range(k or n):
        S=R|{(u,v) for t,v in E for u in range(n) if (u,t) in R}
        if R==S:break
        R=S
    return R

def verify(n,E,x,r,p,q,k,eps,log):
    m=len(E);N=64+n+m
    a=sorted(x+[0]*(k+1),reverse=True)[k]
    b=net(n,E,x);Dstar=4*N*N*a
    d=[z+p[u]-p[v]-q[u]+q[v] for (u,v),z in zip(E,r)]
    A=[i for i in range(m) if abs(d[i])>eps]
    Z=[i for i in range(m) if i not in A]
    zero=[E[i] for i in Z]
    T=set(sorted(range(n),key=lambda v:-abs(b[v]))[:2*k])
    for i in A:T.update(E[i])
    L=[(u,v) for u,v in reach(n,zero,k) if u!=v and u in T and v in T]
    F=[E[i] for i in A]+L
    c=[d[i] for i in A]+[N*eps]*len(L)
    b0=net(n,F,minflow(n,F,[y if i in T else 0 for i,y in enumerate(b)])[0])
    f0,r0=minflow(n,F,b0,c)
    assert net(n,F,f0)==b0
    I=[j for j,h in enumerate(r0) if h<=2*N*N*eps]
    good=[F[j] for j in I]
    R=reach(n,good)
    M=[0]*len(F)
    for j in I:
        u,v=F[j]
        if (v,u) in R:
            M[j]=float('inf') # symbol only
            continue
        # With no return path, maximizing this arc cannot create a negative cycle.
        flow,_=minflow(n,good,b0,[-int(i==j) for i in I])
        M[j]=flow[I.index(j)]
    order=sorted(range(len(F)),key=lambda j:-M[j])
    sets=[]
    for h in range(len(F)+1):
        sel=order[:h]
        U={A[j] for j in sel if j<len(A)}
        bal=net(n,[F[j] for j in sel if j>=len(A)],[1]*h)
        z=minflow(n,zero,bal)[0]
        assert net(n,zero,z)==bal
        tr=reach(n,zero+[(v,u) for (u,v),y in zip(zero,z) if y])
        U.update(i for i in Z if (E[i][1],E[i][0]) in tr)
        assert not sets or U.issuperset(sets[-1])
        sets.append(U)
        if h==len(F) or M[order[h]]<=Dstar:
            assert max([0]+[x[i] for i in range(m) if i not in U])<=(2*N*N+8*N*N*len(F))*a
            log["x-prefix"]+=1
        if not h or M[order[h-1]]>Dstar:
            assert max([0]+[r[i] for i in U])<=N**9*eps
            log["r-prefix"]+=1
    for w in range(m):
        j=next((i for i,U in enumerate(sets) if len(U)>w),len(sets))
        left=sets[j-1] if j else set()
        right=set(range(m))-sets[j] if j<len(sets) else set()
        assert not left.intersection(right) and len(left)<=w and len(right)<m-w
        gl=all(i in left or x[i]<=N**6*a for i in range(m))
        gr=all(i in right or r[i]<=N**9*eps for i in range(m))
        assert gl or gr
        log["both" if gl and gr else ("left only" if gl else "right only")]+=1
    log["graphs"]+=1

if __name__ == '__main__':
    rng=Random(20261227)
    log=Counter()
    for t in range(1500):
        n=rng.randint(3,8);k=rng.randint(1,4)
        E=[(i,i+1) for i in range(n-1)]
        E += [tuple(rng.sample(range(n),2)) for _ in range(rng.randint(2,n+3))]
        x=[rng.choice([0,0,1,5,10**20,10**40]) if u<v else 0 for u,v in E]
        r=[rng.choice([0,0,1,8,10**26,10**44]) if not y else 0 for y in x]
        p=[rng.randint(-20,20) for _ in range(n)]
        eps=rng.choice([0,0,1,10])
        q=[y+rng.randint(-eps,eps) for y in p]
        if t%3==0:q[rng.randrange(n)]+=10**29
        verify(n,E,x,r,p,q,k,eps,log)
    print(dict(log))
