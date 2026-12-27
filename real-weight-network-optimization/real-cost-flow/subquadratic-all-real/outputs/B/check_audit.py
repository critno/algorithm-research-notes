"""Check E07 -> B04 -> B05 without supplying a price to the fitting algorithm.
Run python -B outputs/B/check_audit.py from the workspace. Uses exact small solvers.
"""
from random import Random
from check_front import local,grid,N,stats
from check_repair import forest
from check_split import minflow,net

def fit(n,F,c,k):
    # Unit circulation via private demand points. Supports loops and parallel arcs.
    C=F+[(v,u) for u,v in F]
    cost=c+[-y for y in c]
    demand=[0]*n+[-1]*len(C)
    P=[];w=[]
    for i,((u,v),y) in enumerate(zip(C,cost)):
        demand[v]+=1
        P.extend([(u,n+i),(v,n+i)])
        w.extend([y,0])
    f=minflow(len(demand),P,demand,w)[0]
    assert net(len(demand),P,f)==demand
    flow=f[::2]
    assert all(0<=v<=1 for v in flow)
    assert not any(net(n,C,flow))
    R=[(v,u,-w) if x>0 else (u,v,w) for ((u,v),x,w) in zip(C,flow,cost)]
    _,cc=forest(n,F,c)
    q=[0 if cc[i]==i else None for i in range(n)]
    for _ in range(n):
        changed=False
        for u,v,w in R:
            if q[u] is not None and (q[v] is None or q[v]<q[u]-w):
                q[v]=q[u]-w
                changed=True
        if not changed:break
    assert all(z is not None for z in q)
    assert all(q[u]-q[v]<=w for u,v,w in R)
    rem=[abs(w-q[u]+q[v]) for (u,v),w in zip(F,c)]
    assert sum(rem)==-sum(x*w for x,w in zip(flow,cost))
    t=k*k+k
    tau=sorted(rem,reverse=True)[t] if len(F)>t else 0
    stats["fit calls"]+=1
    stats["positive fitted error"]+=int(tau>0)
    return q,tau

if __name__=="__main__":
    rand=Random(1729)
    V=[0,0,1,N**23,N**151,N**390,N**777]
    for i in range(360):
        n=rand.randrange(2,9)
        F=[(rand.randrange(n),rand.randrange(n)) for _ in range(rand.randrange(4,17))]
        x=[rand.choice(V) if rand.getrandbits(1) else 0 for _ in F]
        r=[0 if y else rand.choice(V) for y in x]
        p=[rand.randrange(-56,58) for _ in range(n)]
        b=net(n,F,x)
        c=[w+p[u]-p[v] for (u,v),w in zip(F,r)]
        k=rand.choice([1,1,2,2,3])
        if i%12==0:grid(n,F,b,c,x,r,p,k,fit)
        d,e=rand.choice(V[:5]),rand.choice(V[:5])
        b[rand.randrange(n)]+=d
        c=[w+rand.randint(-1,1)*e for w in c]
        local(n,F,b,c,x,r,p,d,e,k,400,fit)
    print(dict(stats))

