"""Exact finite checks for 06-response.md. Python 3, standard library."""
from fractions import Fraction as F
from random import Random
from heapq import heappop, heappush
from collections import Counter

R = Random(27122606)


def dijkstra(vertices, root, adj, lens):
    dist = {root: F(0)}
    par, order, heap = {}, [], [(F(0), root)]
    while heap:
        d, v = heappop(heap)
        if d != dist[v]:
            continue
        order.append(v)
        for u, e, sign in adj[v]:
            nd = d + lens[e]
            if u in vertices and (u not in dist or nd < dist[u]):
                dist[u], par[u] = nd, (v, e, sign)
                heappush(heap, (nd, u))
    return dist, par, order


def response(n, edges, adj, unscaled, bad, y, tau):
    m = len(edges)
    a = [e[2] for e in edges]
    c = [e[3] for e in edges]
    L = (4*m+1).bit_length()
    J = 2 + (2*n*m*max(a)-1).bit_length()
    C = 200*L*J
    su = sum(unscaled)
    w = [u/su for u in unscaled]
    lens = [(w[e] + F(1,m))/a[e] for e in range(m)]
    # An abstract tree vertex stores its parent, graph root and signed walk
    # from its parent. Writing out these walks is for the slow check only.
    tree, leaf, integr, clusters = [], {}, {}, []

    def grow(V, r, level, parent=-1, seg=(), price=0):
        h = len(tree)
        tree.append((parent, r, seg))
        assert level <= J
        if len(V) == 1:
            leaf[r], integr[r] = h, price
            return h
        rad = F(2*n, 2**level)
        d, par, order = dijkstra(V, r, adj, lens)
        assert set(d) == V and max(d.values()) <= rad
        residual, kids = set(V), []
        while residual:
            v = min(residual)
            rho = dijkstra(residual, v, adj, lens)[0]
            # Exhaustive enumeration of breakpoints for an independent check.
            for t in sorted({rad/4} | {x for x in rho.values() if rad/4 < x < rad/2}):
                S = {u for u in rho if rho[u] <= t}
                incident = [e for e, (i,j,_,_) in enumerate(edges)
                            if i in residual and j in residual and (i in S or j in S)]
                cut = sum(a[e] for e in incident
                          if (edges[e][0] in S) != (edges[e][1] in S))
                touch = sum(a[e]*lens[e] for e in incident)
                if cut*rad <= 8*L*(F(1,m)+2*touch):
                    break
            else:
                raise AssertionError("no admissible radius")
            residual -= S
            p, u, walk = price, v, []
            while u != r:
                u, e, sign = par[u]
                walk.append((e,sign))
                p -= sign*c[e]
            kids.append(grow(S, v, level+1, h, tuple(reversed(walk)), p))
        clusters.append((kids, par, order))
        return h
        return h

    undone = set(range(n))
    while undone:
        r = min(undone)
        V = set(dijkstra(undone, r, adj, lens)[0])
        grow(V, r, 0)
        undone -= V

    def lineage(i):
        ans = []
        while i != -1:
            ans.append(i)
            i = tree[i][0]
        return ans

    tree_load, direct = Counter(), Counter()
    spoiled = repeated = 0
    for f, (u,v,cap,cost) in enumerate(edges):
        P, Q = lineage(leaf[u]), lineage(leaf[v])
        while P and Q and P[-1] == Q[-1]:
            P.pop()
            Q.pop()
        for h in P+Q:
            tree_load[h] += cap
        steps = [(e,-s) for h in P for e,s in reversed(tree[h][2])]
        steps += [(e,s) for h in reversed(Q) for e,s in tree[h][2]]
        assert len(steps) <= 2*n*J
        travel = F(0)
        i = u
        for e, sign in steps:
            j,k,_,cc = edges[e]
            if sign == -1:
                j,k = k,j
            assert i == j
            i = k
            travel += sign*cc
            direct[e] += cap
        assert i == v and travel == integr[u] - integr[v]
        if len({e for e,s in steps}) < len(steps):
            repeated += 1
        if f in bad or any(e in bad for e,s in steps):
            spoiled += cap
        else:
            assert abs(cost - travel) <= (1+len(steps))*tau
            assert abs(cost - y[u] + y[v]) <= tau
    load = Counter()
    for kids, par, order in clusters:
        sums = Counter()
        for h in kids:
            sums[tree[h][1]] += tree_load[h]
        for i in reversed(order[1:]):
            j,e,_ = par[i]
            load[e] += sums[i]
            sums[j] += sums[i]
    assert load == direct
    assert spoiled <= sum(a[e]+load[e] for e in bad)
    assert sum(w[e]*load[e]/a[e] for e in range(m)) <= C
    return load, C, repeated


def main():
    cases = rounds = repeated = total = 0
    for _ in range(150):
        n = R.randint(2,15)
        y = [F(R.randrange(-30,30),R.randrange(1,12)) for i in range(n)]
        pairs = [(i,R.randrange(i)) for i in range(1,n)]
        pairs += [(R.randrange(n), R.randrange(n)) for i in range(R.randrange(3,2*n+2))]
        R.shuffle(pairs)
        m = len(pairs)
        bad = set(R.sample(range(m), R.randint(1,max(1,m//4))))
        tau = F(R.randrange(3),7)
        edges = []
        adj = [[] for i in range(n)]
        for e,(i,j) in enumerate(pairs):
            a = R.randint(1,15)
            noise = F(R.randrange(10,40)) if e in bad else tau*R.randint(-1,1)
            edges.append((i,j,a,y[i]-y[j]+noise))
            adj[i].append((j,e,1))
            adj[j].append((i,e,-1))
        weights = [F(1) for e in pairs]
        for _ in range(4):
            load,C,rep = response(n,edges,adj,weights,bad,y,tau)
            W = 8*C*sum(edges[e][2] for e in bad)
            z = [min(F(load[e],edges[e][2]),W) for e in range(m)]
            new = [weights[e]*(1+z[e]/W) for e in range(m)]
            assert sum(new) <= sum(weights)*(1+F(C,W))
            weights = new
            rounds += 1
            total += m
            repeated += rep
        cases += 1
    print("graphs",cases,"responses",rounds,"walks",total,"repeated",repeated)


if __name__ == "__main__":
    main()

