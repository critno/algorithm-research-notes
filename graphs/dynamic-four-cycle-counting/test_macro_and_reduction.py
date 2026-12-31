from test_ports import GlobalPorts, Epoch, triple
from itertools import combinations, product
import random

def bench_macro(seed=1371,trials=25,n=8,steps=100):
    rng=random.Random(seed);queries=0;rebuilds=0;promotions=0
    for trial in range(trials):
        # Both contexts built independently; deliberately different light caps
        old=GlobalPorts(n,rng.randint(2,5))
        for k,u,v in product(range(3),range(n),range(n)):
            if rng.random()<.4:old.edit(k,u,v,1)
        current=old;private=None;log=[]
        T=5;H=4
        inst=Epoch(current,T,H)
        for j in range(steps):
            if j%20==0:
                private=GlobalPorts(n,rng.randint(2,6))
                E=[(k,u,v) for k,L in enumerate(current.edge) for u,v in L]
                rng.shuffle(E)
                for k,u,v in E:private.edit(k,u,v,1)
                log=[]
            k=rng.randrange(3);u=rng.randrange(n);v=rng.randrange(n)
            s=-1 if (u,v) in current.edge[k] else 1
            current.edit(k,u,v,s);inst.edit(k,u,v,s)
            log.append((k,u,v,s))
            if j%20>=10:
                for _ in range(min(2,len(log))):private.edit(*log.pop(0))
            if j%20==19:
                assert not log
                assert [set(L) for L in current.edge]==[set(L) for L in private.edge]
                current.check();private.check()
                # Micro instance deliberately borrows immutable OLD tag snapshot.
                # Switching global physical labels cannot change its answers.
                promotions+=current.promotions
                current=private;rebuilds+=1
            if j%8==7:inst=Epoch(current,T,H)
            A,B,C=[{e:1 for e in L} for L in current.edge]
            for _ in range(2):
                a=rng.randrange(n);b=rng.randrange(n)
                assert inst.query(a,b)==triple(A,B,C,a,b);queries+=1
    print('macro scale switches',rebuilds,'queries across independent global tag sets',queries,'old promotions',promotions)

def exhaust_reduction(n=5):
    edges=list(combinations(range(n),2));t=0;transitions=0
    for mask in range(1<<len(edges)):
        E={e for i,e in enumerate(edges) if mask>>i&1}
        arcs={(a,b) for u,v in E for a,b in ((u,v),(v,u))}
        deg=[sum((u,v) in arcs for v in range(n)) for u in range(n)]
        walk=sum((a,b) in arcs and (b,c) in arcs and (c,d) in arcs and (d,a) in arcs for a,b,c,d in product(range(n),repeat=4))
        real=sum((a,b) in arcs and (b,c) in arcs and (c,d) in arcs and (d,a) in arcs and len({a,b,c,d})==4 for a,b,c,d in product(range(n),repeat=4))//8
        assert (walk-2*len(E)-4*sum(d*(d-1)//2 for d in deg))==8*real
        # One original edge update across four layer relations, eight events,
        # maintaining 4-layer cycle count through affected 3-path entries.
        if mask==0 or mask%17==0:
            L=[{e:1 for e in arcs} for _ in range(4)]
            count=walk
            for (u,v) in edges:
                inds=[(i,a,b) for i in range(4) for a,b in ((u,v),(v,u))]
                sign=-1 if (u,v) in E else 1
                for i,a,b in inds:
                    A,B,C=L[(i+1)%4],L[(i+2)%4],L[(i+3)%4]
                    count+=sign*triple(A,B,C,b,a)
                    if sign<0:del L[i][a,b]
                    else:L[i][a,b]=1
                    assert count==sum(L[0].get((a,b),0)*L[1].get((b,c),0)*L[2].get((c,d),0)*L[3].get((d,a),0) for a,b,c,d in product(range(n),repeat=4))
                    transitions+=1
                # reverse, don't carry changes to next physical edge test
                for i,a,b in reversed(inds):
                    if sign<0:L[i][a,b]=1
                    else:del L[i][a,b]
                count=walk
        t+=1
    print('undirected graph reduction exhaustive n',n,'graphs',t,'layered intermediate single-edge deltas',transitions)

if __name__=='__main__':
    bench_macro()
    exhaust_reduction()
