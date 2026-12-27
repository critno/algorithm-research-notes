"""Small exact checks for D/07. Run python -B outputs/D/check_terminal.py (NetworkX)."""
from collections import Counter
from itertools import combinations
from random import Random
import networkx as nx

stats = Counter()
rng = Random(713213)
L = 18
B = 4096*L
ROUNDS = (2**20)*B*B*L
H = (2**24)*ROUNDS*L
D = H*ROUNDS


def split(G, den):
    """The Gram matrix is G/den. All comparisons are on integers."""
    r = len(G)
    energy = sum(G[i][i] for i in range(r))-den
    if energy*16 <= den:
        return None
    dist = [[G[i][i]+G[j][j]-2*G[i][j] for j in range(r)] for i in range(r)]
    o = min(range(r), key=lambda i: sum(dist[i]))
    assert sum(dist[o]) <= 2*energy
    far = {i for i in range(r) if dist[o][i]*r >= 16*energy}
    if 16*sum(dist[o][i] for i in far) >= energy:
        stats["far steps"] += 1
        return set(sorted(range(r), key=dist[o].__getitem__)[:r//2])
    stats["ball steps"] += 1
    rest = set(range(r))
    inside = set()
    while len(inside)*512 < r:
        z = min(rest)
        cur = {i for i in rest if not dist[z][i]}
        for j in range(1, B+1):
            near = {i for i in rest if dist[z][i]*r*(4*B)**2 <= j*j*energy}
            if 1024*len(near) <= 1025*len(cur):
                break
            cur = near
        else:
            raise AssertionError("no short-growth radius")
        inside |= cur
        rest -= near
    assert len(rest)*256 >= r and len(inside)*512 >= r
    side = min([inside, rest], key=len)
    return side | set(sorted(set(range(r))-side)[:r//2-len(side)])


def matching(V, E, labels, A):
    """Route integer label paths, or obtain a terminal-balanced cut."""
    src, snk = -1, -2
    left = Counter(labels[i] for i in A)
    right = Counter(labels[i] for i in range(len(labels)) if i not in A)
    J = nx.DiGraph()
    for v in V:
        J.add_edge(src, v, capacity=left[v])
        J.add_edge(v, snk, capacity=right[v])
    for (u, v), count in Counter(E+[e[::-1] for e in E]).items():
        if u != v:
            J.add_edge(u, v, capacity=H*count)
    val, flow = nx.maximum_flow(J, src, snk)
    if (len(A)-val)*1024*ROUNDS >= len(labels):
        _, (cut, _) = nx.minimum_cut(J, src, snk)
        return cut & V, None
    routes = nx.DiGraph()
    for u in flow:
        for v, f in flow[u].items():
            if f:
                routes.add_edge(u, v, x=f)
    source, sink = set(A), set(range(len(labels)))-A
    pairs = []
    for _ in range(val):
        route = nx.shortest_path(routes, src, snk)
        i = min(k for k in source if labels[k] == route[1])
        j = min(k for k in sink if labels[k] == route[-2])
        pairs.append((i, j, False))
        source.remove(i)
        sink.remove(j)
        for u, v in zip(route, route[1:]):
            routes[u][v]["x"] -= 1
            if not routes[u][v]["x"]:
                routes.remove_edge(u, v)
    pairs.extend((i, j, True) for i, j in zip(sorted(source), sorted(sink)))
    return None, pairs


def evolve(G, pairs):
    mate = [None]*len(G)
    for i, j, _ in pairs:
        mate[i], mate[j] = j, i
    return [[G[i][j]+G[i][b]+G[a][j]+G[a][b] for j, b in enumerate(mate)]
            for i, a in enumerate(mate)]


def crossing(E, S):
    return sum((u in S) != (v in S) for u, v in E)


def masks(V):
    order = sorted(V)
    for k in range(len(order)+1):
        for s in combinations(order, k):
            yield set(s)


def game(V, E, d):
    labels = [u for u in sorted(V) for _ in range(2*d[u])]
    r = len(labels)
    gram = [[int(i == j) for i in range(r)] for j in range(r)]
    den = 1
    a = Counter()
    routes = []
    for _ in range(ROUNDS+1):
        A = split(gram, den)
        if A is None:
            for S in masks(V):
                side = sum(u in S for u in labels)
                count = sum((u in S) != (v in S) for u, v in routes)
                assert 4*count >= min(side, r-side)
            return None, a
        cut, pairs = matching(V, E, labels, A)
        if cut is not None:
            return cut, None
        for i, j, fake in pairs:
            if fake:
                a[labels[i]] += 1
                a[labels[j]] += 1
            routes.append((labels[i], labels[j]))
        old = sum(gram[i][i] for i in range(r))-den
        gram = evolve(gram, pairs)
        den *= 4
        new = sum(gram[i][i] for i in range(r))-den
        assert (old*4-new)*256*128*B**2 >= old*4
    raise AssertionError("game did not terminate")


def trim(V, E, d, a, cap):
    total = sum(d[v] for v in V)
    assert sum(a.values())*256 <= total
    for S in masks(V):
        mass = sum(d[v] for v in S)
        if mass*2 <= total:
            assert mass <= 2*(cap*crossing(E, S)+sum(a[v] for v in S))
    net = nx.DiGraph()
    for v in V:
        net.add_edge(-1, v, capacity=8*a[v])
        net.add_edge(v, -2, capacity=d[v])
    for (u, v), cnt in Counter(E+[e[::-1] for e in E]).items():
        if u != v:
            net.add_edge(u, v, capacity=16*cap*cnt)
    _, (P, _) = nx.minimum_cut(net, -1, -2)
    P &= V
    assert sum(d[u] for u in P)*32 <= total
    assert crossing(E, P)*512*cap <= total
    C = V-P
    core = [f for f in E if set(f) <= C]
    w = Counter({u: d[u] for u in C})
    for u, v in E:
        if (u in C) != (v in C):
            w[u if u in C else v] += 1
    for S in masks(C):
        assert min(sum(w[u] for u in S), sum(w[u] for u in C-S)) <= 8*cap*crossing(core, S)
    stats["trim"] += 1
    stats["nonempty trim"] += bool(P)
    return P


def decompose(V, E, base):
    def visit(W):
        inner = [a for a in E if set(a) <= W]
        d = Counter({u: base[u] for u in W})
        for u, v in E:
            if (u in W) != (v in W):
                d[u if u in W else v] += 1
        t = sum(d.values())
        if t <= 1:
            return [W] if W else []
        P, bad = game(W, inner, d)
        if P is not None:
            stats["splits"] += 1
            assert crossing(inner, P)*H <= 2*t
            assert min(sum(d[u] for u in P), sum(d[u] for u in W-P))*1024*ROUNDS >= t
            return visit(P)+visit(W-P)
        P = trim(W, inner, d, bad, D)
        return [W-P]+visit(P)
    return visit(V)


def one():
    n = rng.randint(3, 9)
    V = set(range(n))
    E = [(rng.randrange(n), rng.randrange(n)) for _ in range(rng.randint(4, 14))]
    true = [rng.randint(-1000, 1000) for _ in V]
    k = rng.randint(1, 3)
    bad = set(rng.sample(range(len(E)), k))
    c = [true[u]-true[v]+(rng.randint(200, 10000) if i in bad else rng.randint(-2, 2))
         for i, (u, v) in enumerate(E)]
    G = nx.MultiDiGraph()
    G.add_nodes_from(V)
    for i, ((u, v), w) in enumerate(zip(E, c)):
        G.add_edge(u, v, 2*i, capacity=1, weight=w)
        G.add_edge(v, u, 2*i+1, capacity=1, weight=-w)
    opt, x = nx.network_simplex(G)
    R = nx.MultiDiGraph()
    R.add_nodes_from(V)
    for u, v, key, info in G.edges(keys=True, data=True):
        if x[u][v][key]:
            R.add_edge(v, u, key, weight=-info["weight"])
        else:
            R.add_edge(u, v, key, weight=info["weight"])
    q = {}
    for C in nx.weakly_connected_components(R):
        dist = nx.single_source_bellman_ford_path_length(R, min(C))
        q.update({v: -t for v, t in dist.items()})
    red = [w-q[u]+q[v] for (u, v), w in zip(E, c)]
    assert sum(map(abs, red)) == -opt
    exc = set(sorted(range(len(E)), key=lambda i: -abs(red[i]))[:k*k+k])
    J = [f for i, f in enumerate(E) if i not in exc]
    initial = Counter(v for i in exc for v in E[i])
    parts = decompose(V, J, initial)
    owner = {v:i for i, C in enumerate(parts) for v in C}
    cross = {i for i, (u, v) in enumerate(E) if i not in exc and owner[u] != owner[v]}
    assert len(cross) <= sum(initial.values())
    M = cross | exc
    for p in (true, [rng.randint(-5, 5) for _ in V], [0]*n):
        err = [abs(w-p[u]+p[v]) for (u, v), w in zip(E, c)]
        tau = sorted(err, reverse=True)[k]
        I = {i for i, w in enumerate(err) if w > tau}
        assert all(abs(w) <= 6*n*n*tau for i, w in enumerate(red) if i not in exc)
        mass = Counter(v for i in M for v in E[i])
        comp, lost = {}, set()
        for j, C in enumerate(parts):
            H0 = nx.Graph()
            H0.add_nodes_from(C)
            H0.add_edges_from(f for i, f in enumerate(E) if i not in exc|I and set(f) <= C)
            best = max(nx.connected_components(H0), key=lambda U: sum(mass[v] for v in U))
            v = min(best)
            comp[j] = p[v]-q[v]
            lost |= C-best
        assert sum(mass[v] for v in lost) <= 16*D*k
        for i in M-I:
            u, v = E[i]
            if u not in lost and v not in lost:
                assert abs(red[i]-comp[owner[u]]+comp[owner[v]]) <= 15*n**3*tau
        stats["projections"] += 1
    stats["graphs"] += 1


if __name__ == "__main__":
    for it in range(160):
        one()
    for r in (32, 64, 96, 128):
        # One label is unchanged. The others have been averaged in a separate block.
        G = [[int(i != 0 and j != 0) for j in range(r)] for i in range(r)]
        G[0][0] = r-1
        assert 0 not in split(G, r-1)
    for k in range(1, 11):
        # A synthetic trim instance satisfying (4), with a real crossing edge.
        mass = Counter({0: 4096*k, 1:k, 2:k, 3:4*k})
        cut = trim({0, 1, 2, 3}, [(0, 1), (0, 2), (1, 3)], mass, Counter({3:7*k}), k)
        assert 3 in cut and 0 not in cut
    print(dict(stats))
