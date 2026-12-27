"""End-to-end executable check of note 01 on exact common-unit integer inputs.

This reference deliberately expands tables, uses slow scans and Bellman-Ford,
and does not implement the data structures used for the claimed complexity.
"""
from collections import Counter
from random import Random
from itertools import product
from check_prefix import scale, net
from check_forests import predict
from check_price import canonical


def feasible(n, edges, caps, b):
    if sum(b):
        return None
    aux = [(v,n) if b[v]>0 else (n,v) for v in range(n) if b[v]]
    flow = [abs(t) for t in b if t]
    m = len(edges)
    _, z, _ = scale(n+1, edges+aux, b+[0], caps+flow, [0]*m+[1]*len(aux),
                     [0]*m+flow, 1, measurement=True)
    if any(z[m:]):
        return None
    return z[:m]


def probe(d, arcs, caps, b, x, w, radius, mult):
    C = 4*radius
    clip = [min(C,max(-C,t)) for t in w]
    p,z,prec = scale(d,arcs,b,caps,clip,x,C,measurement=True,multiplier=mult)
    corrected = []
    for (i,j),u,c,f in zip(arcs,caps,clip,z):
        a, s = c*prec, p[i]-p[j]
        v = max(a,s) if not f else min(a,s) if f==u else s
        assert abs(v-a)<=C
        corrected.append(v)
    v = canonical(d,arcs,caps,corrected,z)
    if 2*max(map(abs,v)) <= 3*radius*prec:
        return v,prec,d*C
    return None


def solve(n, edges, caps, costs, b, stats):
    assert all(u>0 for u in caps)
    x = feasible(n,edges,caps,b)
    if x is None:
        return None
    d = n+1
    arcs = [(i+1,j+1) for i,j in edges] + [(0,i+1) for i in range(n)]
    u = caps+[1]*n
    c = costs+[0]*n
    b0 = [0]+b
    x = x+[0]*n
    tables = {}
    for ij,t in zip(arcs,c):
        if ij[0]!=ij[1]:
            tables.setdefault(ij,Counter())[t] += 1
    # Scale all test costs by four so the initial min/4 radius is integral.
    while True:
        q,heads = predict(d,tables,stats)
        w = [4*(t-q[i]+q[j]) for (i,j),t in zip(arcs,c)]
        keys = sorted(abs(t) for t in w if t)
        stats["centers"] += 1
        if not keys or probe(d,arcs,u,b0,x,w,keys[0]//4,1):
            break
        mult = 1
        while True:
            lo,hi = -1,len(keys)-1
            while hi-lo>1:
                mid = (lo+hi)//2
                if probe(d,arcs,u,b0,x,w,2*d*keys[mid],mult):
                    hi = mid
                else:
                    lo = mid
            v,prec,e = probe(d,arcs,u,b0,x,w,2*d*keys[hi],mult)
            delta = Counter()
            updated = {}
            for (i,j),items in tables.items():
                for t,count in items.items():
                    if abs((t-q[i]+q[j])*4*prec-v[i]+v[j]) <= 2*e:
                        updated.setdefault((i,j),Counter())[t] = count
                    else:
                        delta[i,j] += count
            if any(4*sum(delta[ij] for ij in pairs)>=j for j,pairs in heads):
                tables = updated
                break
            stats["refined"] += 1
            mult *= 16
    p = q[1:]
    red = [t-p[i]+p[j] for (i,j),t in zip(edges,costs)]
    z = [u if r<0 else 0 for u,r in zip(caps,red)]
    ids = [e for e,r in enumerate(red) if r==0]
    r = feasible(n,[edges[e] for e in ids],[caps[e] for e in ids],
                 [s-t for s,t in zip(b,net(n,edges,z))])
    assert r is not None
    for e,f in zip(ids,r):
        z[e] = f
    assert net(n,edges,z)==b
    assert canonical(d,arcs,u,c,z+[0]*n)==q
    return z,p


def run():
    rng = Random(45183)
    stats = Counter()
    for index in range(600):
        n = rng.randint(2,6)
        m = rng.randint(n,9)
        edges = [tuple(rng.sample(range(n),2)) for _ in range(m)]
        if index%3==0:
            edges[-1] = edges[0]
        caps = [rng.choice([1,1,2,3]) for _ in edges]
        b = net(n,edges,[rng.randint(0,u) for u in caps])
        if index%5==0:
            b[0] += 2
            b[1] -= 2
        sh = [rng.randrange(-20,21)*10**20 for _ in range(n)]
        costs = [sh[i]-sh[j]+rng.choice([-1,0,0,1])*rng.choice([1,2,10**10])
                 for i,j in edges]
        result = solve(n,edges,caps,costs,b,stats)
        choices = (v for v in product(*(range(u+1) for u in caps)) if net(n,edges,v)==b)
        best = min((sum(t*f for t,f in zip(costs,v)) for v in choices),default=None)
        assert (result is None)==(best is None)
        if result is not None:
            z,p = result
            assert sum(t*f for t,f in zip(costs,z))==best
            assert all(0<=f<=u for f,u in zip(z,caps))
            stats["solved"] += 1
        else:
            stats["infeasible"] += 1
    print(dict(stats))


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    run()
