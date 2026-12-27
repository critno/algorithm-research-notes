"""Finite exact checks of the batch algorithm. Python 3.11+, NetworkX 3.6.
Use small integer instances only. This intentionally uses slow independent checks.
The lex pair is scalarized only for this test on exact integer costs; the proof
uses two solves and does not use an input gap. No production time bound here.
"""
from collections import Counter
from functools import lru_cache
import random
import networkx as nx

zero = (0, 0)
stats = Counter()


def add(a, b):
    return (a[0]+b[0], a[1]+b[1])


def sub(a, b):
    return (a[0]-b[0], a[1]-b[1])


def plus(a):
    return max(zero, a)


def bitset(s):
    while s:
        yield s & -s
        s &= s-1


def cardinal(g):
    return len(nx.max_weight_matching(g, maxcardinality=True))


def ge(g):
    k = cardinal(g)
    ds = {v for v in g if cardinal(g.subgraph(set(g)-{v})) == k}
    a = {w for v in ds for w in g[v]}-ds
    cs = [tuple(sorted(c)) for c in nx.connected_components(g.subgraph(ds))]
    nei = {v: [i for i, c in enumerate(cs) if set(c).intersection(g[v])]
           for v in a}
    d = len(g)-2*k
    assert d == len(cs)-len(a)
    return d, cs, nei


def slots(cs, nei, q, mandatory=None, optional=None, prefer=None):
    # Inject q copies of A. Dummies claim unused capacity, with specified quotas.
    mandatory = mandatory or Counter()
    optional = optional or Counter()
    prefer = prefer or set()
    r = nx.MultiDiGraph()
    r.add_node('d', demand=-(len(cs)-len(nei))*q+sum(mandatory.values()))
    for v, ns in nei.items():
        r.add_node(-v, demand=-q)
        for i in ns:
            r.add_edge(-v, i, capacity=q, weight=-int(i in prefer))
    for i in range(len(cs)):
        r.add_node(i, demand=q-mandatory[i])
        r.add_edge('d', i, key='extra', capacity=optional[i], weight=-1)
        r.add_edge('d', i, key='free', capacity=q, weight=0)
    _, f = nx.network_simplex(r)
    return ([f['d'][i]['extra'] for i in range(len(cs))],
            [i for i in range(len(cs)) if f['d'][i]['free']])


def transport(roots, kids, z, arcs, credit, q, n):
    # Integral scaling q. Use one reservoir. Costs are pairs, z is a multiple of two.
    b = q+1
    inf = n*b+1
    net = nx.MultiDiGraph()
    rec = []
    scale = 2*n*inf+1
    def arc(i, j, cap, low=0, cost=zero):
        key = len(rec)
        net.add_edge(i, j, key=key, capacity=cap-low, weight=cost[0]*scale+cost[1])
        net.nodes[i]['demand'] = net.nodes[i].get('demand', 0)+low
        net.nodes[j]['demand'] = net.nodes[j].get('demand', 0)-low
        rec.append((i, j, cap, low, cost))
        return key
    lo, free, ext = {}, {}, {}
    def build(s, parent, side):
        u, v = (side,s,0), (side,s,1)
        def edge(i, j, *args):
            return arc(i, j, *args) if side==0 else arc(j, i, *args)
        if parent is None:
            lo[side,s] = edge('r', u, inf, q-credit[s])
        else:
            edge(parent, u, inf)
        free[side,s] = edge(u, v, b)
        if s in kids:
            assert z[s]%2 == 0
            edge(u, v, inf, 0, (z[s]//2,1))
            for t in kids[s]:
                build(t, v, side)
    for s in roots:
        for side in (0,1):
            build(s, None, side)
    for u, v, w in arcs:
        for i, j in ((u,v),(v,u)):
            ext[i,j] = arc((0,i,1), (1,j,1), inf, 0, (w,0))
    _, flow = nx.network_simplex(net)
    vals, res = [], []
    for k, (i, j, cap, low, c) in enumerate(rec):
        val = flow[i][j][k]+low
        vals.append(val)
        if val<cap:
            res.append((i,j,c))
        if val>low:
            res.append((j,i,sub(zero,c)))
    # Recover potentials in the actual ordered group. A residual negative
    # cycle or scalarization error is detected here.
    pot = {v:zero for v in net}
    for _ in range(len(net)):
        change = False
        for i,j,c in res:
            y = add(pot[i],c)
            if y<pot[j]:
                change = True
                pot[j] = y
        if not change:
            break
    else:
        raise AssertionError("negative lex residual cycle")
    def rc(k):
        i,j,cap,low,c = rec[k]
        return add(c, sub(pot[i],pot[j]))
    a = {s:add(plus(rc(lo[0,s])), plus(rc(lo[1,s]))) for s in roots}
    drop = {s:add(plus(sub(zero,rc(free[0,s]))),plus(sub(zero,rc(free[1,s]))))
            for side,s in free if side==0}
    upper = {s:(z[s],2) for s in kids}
    before = tuple(map(sum,zip(*drop.values())))
    def pack(s):
        if s not in kids:
            return [s] if drop[s]>zero else []
        ls = [v for t in kids[s] for v in pack(t)]
        for v in ls:
            amount = min(sub(upper[s],drop[s]),drop[v])
            assert amount>=zero
            drop[s] = add(drop[s],amount)
            drop[v] = sub(drop[v],amount)
        return [v for v in ls+[s] if drop[v]>zero]
    for s in roots:
        pack(s)
    assert before == tuple(map(sum,zip(*drop.values())))
    x = {(u,v):vals[ext[u,v]]+vals[ext[v,u]] for u,v,w in arcs}
    deg = Counter()
    for (u,v), value in x.items():
        deg[u] += value
        deg[v] += value
    X = {s:sum(deg[i] for i in bitset(s)) for s in drop}
    shift = {}
    def place(s, p):
        p = sub(p,drop[s])
        if s in kids:
            for t in kids[s]:
                place(t,p)
        else:
            shift[s] = p
    for s in roots:
        place(s, a[s])
        assert X[s]>=2*(q-credit[s])
        if a[s]>zero:
            assert X[s]==2*(q-credit[s])
    for s in drop:
        if drop[s]>zero:
            assert X[s]>=2*b
            assert all(drop[t]==upper[t] for t in kids if s!=t and s&t==s)
        if s in kids:
            assert zero<=drop[s]<=upper[s]
        if s not in kids or drop[s]<upper[s]:
            assert X[s]<=2*b
    for i,j,w in arcs:
        assert add(shift[i],shift[j])<=(2*w,0)
        if x[i,j]:
            assert add(shift[i],shift[j])==(2*w,0)
    return a, drop, upper, shift, x


def run(n, edges, label):
    c = {(1<<i,1<<j): w for (i,j),w in edges.items()}
    V = (1<<n)-1
    @lru_cache(None)
    def brute(mask):
        if mask==0:
            return 0
        a = mask & -mask
        return min((c[a,b]+brute(mask-a-b) for b in bitset(mask-a) if (a,b) in c),
                   default=float('inf'))
    opt = brute(V)
    assert opt<float('inf')
    y = {v:min(0,min(c.values())) for v in bitset(V)}
    kids, z, tokens = {}, {}, Counter()
    roots = set(y)
    multiplier = 1
    def cost(i,j):
        return c[i,j]*multiplier-y[i]-y[j]+sum(z[s] for s in kids if s&i and s&j)
    def owner(sets):
        return {v:s for s in sets for v in bitset(s)}
    def quotient(parts):
        top = owner(parts)
        G = nx.Graph()
        G.add_nodes_from(parts)
        for i,j in c:
            if i in top and j in top and top[i]!=top[j] and cost(i,j)==0:
                G.add_edge(top[i],top[j])
        return G
    def check():
        assert all(z[s]>=0 for s in kids)
        assert all(cost(*e)>=0 for e in c)
        assert sum(y.values())-sum(z[s]*(s.bit_count()//2) for s in kids)<=opt*multiplier
        for s, ts in kids.items():
            assert sum(ts)==s and len(ts)%2==1 and len(ts)>=3
            g = quotient(ts)
            assert all(2*cardinal(g.subgraph(set(ts)-{v}))==len(ts)-1 for v in ts)
    def credits():
        return Counter({s:sum(tokens[t] for t in kids if t&s==t) for s in roots})
    D, d, q, totalF, retired, turns = 0, n, 0, 0, 0, 0
    for turn in range(10*n+10):
        check()
        d, comps, nei = ge(quotient(roots))
        if not d:
            assert sum(y.values())-sum(z[s]*(s.bit_count()//2) for s in kids)==opt*multiplier
            stats['instances'] += 1
            stats['longest'] = max(stats['longest'],turn)
            return
        if D==0 or 2*d<=D:
            D = d
            q = 2*((64*n+D-1)//D)
            tokens.clear()
            totalF = retired = turns = 0
        turns += 1
        ctr = credits()
        required = Counter({i:sum(ctr[s] for s in comp) for i,comp in enumerate(comps)})
        assert sum(required.values())==sum(tokens.values())
        slots(comps, nei, q, mandatory=required)
        old = set(roots)
        top = owner(roots)
        arcs = [(i,j,cost(i,j)) for i,j in c if top[i]!=top[j]]
        a, drop, upper, shift, x = transport(roots, kids, z, arcs, ctr, q, n)
        P = {s for s in roots if a[s]>zero}
        L = {s for s in roots if any(drop[v]>zero for v in drop if s&v==v)}
        assert not (L & P)
        for v in y:
            y[v] = 2*y[v]+shift[v][0]
        multiplier *= 2
        released = {s for s in kids if upper[s]==drop[s]}
        F = sum(len(kids[s]) for s in released)
        totalF += F
        for s in kids:
            z[s] = 2*z[s]-2*drop[s][0]+2*a.get(s,zero)[0]
        stats['released'] += len(released)
        stats['zero-price-release'] += sum(upper[s][0]==0 for s in released)
        stats['multilevel-release'] += any(s!=t and s&t==t for s in released for t in released)
        stats['retained-zero'] += sum(z[s]==0 for s in kids if s not in released)
        oldtotal = sum(tokens.values())
        for s in list(tokens):
            if top[s & -s] in L:
                del tokens[s]
        for s in released:
            assert z.pop(s)==0 and tokens[s]==0
            del kids[s]
        roots = (set(kids)|set(y))-{t for cset in kids.values() for t in cset}
        assert old-L<=roots
        check()
        g = quotient(roots)
        dp, comps, nei = ge(g)
        assert dp<=d
        stats['flat-deficit'] += (dp==d)
        stats['rounds'] += 1
        newtop = owner(roots)
        for (i,j),flow in x.items():
            if flow:
                assert g.has_edge(newtop[i],newtop[j])
        ci = {s:i for i,comp in enumerate(comps) for s in comp}
        req = Counter()
        for t in tokens:
            s = newtop[t & -t]
            if s in ci:
                req[ci[s]] += tokens[t]
        kept,_ = slots(comps,nei,q,optional=req)
        assert sum(kept)>=oldtotal-q*(d-dp)
        retired += oldtotal-sum(kept)
        assert retired<=q*(D-dp) and totalF<=2*n+retired
        rem = kept.copy()
        for t in list(tokens):
            s = newtop[t & -t]
            if s in ci:
                i = ci[s]
                tokens[t] = min(tokens[t], rem[i])
                rem[i] -= tokens[t]
            else:
                del tokens[t]
        assert not any(rem)
        _,exposed = slots(comps,nei,1,prefer={i for i,cset in enumerate(comps) if len(cset)==1})
        offer = Counter({i:q//2 for i in exposed if 1<len(comps[i])<=q//2})
        assert (len(offer)+F-dp)*q>=-5*n
        accepted,_ = slots(comps,nei,q,Counter(dict(enumerate(kept))),offer)
        num = 0
        for i in offer:
            if accepted[i]<q//2:
                continue
            ts = comps[i]
            s = sum(ts)
            assert s not in kids
            stats['nested'] += any(t in kids for t in ts)
            roots.difference_update(ts)
            roots.add(s)
            z[s] = 0
            kids[s] = ts
            tokens[s] = len(ts)
            num += 1
        assert (num+F-dp)*q>=-9*n and sum(tokens.values())<=2*n
        assert len(roots)-2*cardinal(quotient(roots))==dp
        stats['created'] += num
    raise AssertionError(("round cap",label))


def trials():
    rng = random.Random(73371)
    for n in (4,6,8,10,12,14,16,18):
        for idx in range(24):
            p = rng.choice((0.22,0.4,0.8,1))
            costs = rng.choice(([-1,0,1], [0,0,0,7], list(range(-200,100)), [0,1,3,2**100,2**100+1]))
            e = {(i,j):rng.choice(costs) for i in range(n) for j in range(i+1,n)
                 if (i%2==0 and j==i+1) or rng.random()<p}
            run(n,e,(n,idx))
    for idx in range(60):
        n = 12 if idx<40 else 18
        e = {(i,j):0 for i in range(n) for j in range(i+1,n) if i//3==j//3}
        for i in range(n):
            for j in range(i+1,n):
                if i//3!=j//3 and ((i%2==0 and j==i+1) or rng.random()<0.32):
                    e[i,j] = rng.randint(1,20)
        if n==12:
            for i in range(3):
                e[i,3+3*i] = 1
            if idx==0:
                e = {k:w for k,w in e.items() if w<=1}
        run(n,e,("triangles",idx))
    print(dict(stats))



def nested_star(depth):
    # Four recursive odd blocks. Intergroup edges are forced PM edges.
    # Their central ports all lie in a single bottom triangle.
    size = 3**depth
    e = {}
    def piece(v, k):
        if k==0:
            return
        h = 3**(k-1)
        for i in range(3):
            piece(v+i*h, k-1)
        for i,j in ((0,1),(1,2),(0,2)):
            e[v+i*h, v+j*h] = 0 if k==1 else 10**(k-2)
    for i in range(4):
        piece(i*size,depth)
    for i in range(3):
        e[i,(i+1)*size] = 10**(depth+1)
    run(4*size,e,("nested",depth))


if __name__=="__main__":
    trials()
    for depth in (2,3):
        nested_star(depth)
    print("Including forced nested releases",dict(stats))
    assert stats["instances"]==254 and stats["multilevel-release"]>=2
