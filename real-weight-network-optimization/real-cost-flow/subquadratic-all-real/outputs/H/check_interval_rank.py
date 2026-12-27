"""Independent exact checks of G09's interval propagation. Requires NetworkX."""

from collections import Counter
from fractions import Fraction as F
from random import Random

import networkx as nx


def l1(vertices, inside):
    g = nx.MultiDiGraph()
    g.add_nodes_from(vertices)
    arcs = [(a, b, s*c) for u, v, c, _ in inside
            for a, b, s in ((u, v, 1), (v, u, -1))]
    for k, (a, b, c) in enumerate(arcs):
        g.add_edge(a, b, key=k, capacity=1, weight=c)
    opt, flow = nx.network_simplex(g)
    h = nx.MultiDiGraph()
    h.add_nodes_from(vertices)
    for k, (a, b, c) in enumerate(arcs):
        if flow[a][b][k]:
            h.add_edge(b, a, weight=-c)
        else:
            h.add_edge(a, b, weight=c)
    d = nx.single_source_bellman_ford_path_length(h, min(vertices))
    assert len(d) == len(vertices)
    q = {v: -d[v] for v in vertices}
    assert -opt == sum(abs(c-q[u]+q[v]) for u, v, c, _ in inside)
    return q


def partition(vertices, edges, skew, rng):
    # Generate connected pieces; no large-graph expander routine is simulated.
    order = [(a, b) for a, b, _, _ in edges]
    rng.shuffle(order)
    groups = {v: {v} for v in vertices}
    for a, b in order:
        g, h = groups[a], groups[b]
        if g is h or len(g) + len(h) > 7:
            continue
        joined = g | h
        for w in joined:
            groups[w] = joined
        if skew:
            break
    return {min(part): part for part in groups.values()}


def component(verts, inside, outgoing, sizes, y, tau, q, bad, B, stat):
    wt = {v: 0 for v in verts}
    for a, b, _, _ in inside:
        wt[a] += 1
        wt[b] += 1
    for v in outgoing:
        wt[v] += B
    size = sum(sizes[v] for v in verts)
    tot = sum(wt.values())
    # Use the actual expansion of this tiny piece, by enumeration.
    phi = F(1)
    order = sorted(verts)
    for mask in range(1, 1 << (len(verts)-1)):
        s = {v for i, v in enumerate(order) if mask >> i & 1}
        w = sum(wt[v] for v in s)
        cap = sum((a in s) != (b in s) for a, b, _, _ in inside)
        phi = min(phi, F(cap, min(w, tot-w)))
    assert phi > 0
    z = {v: y[v]-q[v] for v in verts}
    segs = sorted((z[v]-sizes[v]*tau/2, z[v]+sizes[v]*tau/2, v)
                  for v in verts)
    parts = []
    for lo, hi, v in segs:
        if not parts or lo > parts[-1][1]:
            parts.append([lo, hi, {v}])
        else:
            if lo == parts[-1][1]:
                stat["touching"] += 1
            parts[-1][1] = max(parts[-1][1], hi)
            parts[-1][2].add(v)
    below = set()
    for lo, hi, center in parts:
        if 2 * sum(wt[v] for v in below | center) >= tot:
            break
        below |= center
    above = verts - below - center
    midpoint = (lo + hi) / 2
    assert hi-lo <= size*tau
    radius = (size-1)*tau/2
    for v in center:
        assert abs(midpoint-z[v])+(sizes[v]-1)*tau/2 <= radius
    bad_count = sum(k in bad for _, _, _, k in inside)
    for s in (below, above):
        w = sum(wt[v] for v in s)
        assert 2*w <= tot
        if s:
            stat["strict_cuts"] += 1
        cross = [(a, b, c, k) for a, b, c, k in inside if (a in s) != (b in s)]
        assert phi*w <= len(cross) <= 2*bad_count
        for a, b, c, k in cross:
            if k not in bad:
                assert (c-q[a]+q[b])*(z[a]-z[b]) > 0
    for a, b, c, k in inside:
        if k not in bad and a in center and b in center:
            assert abs(c-q[a]+q[b]) <= size*tau
    assert phi*B*sum(v not in center for v in outgoing) <= 4*bad_count
    stat["clusters"] += 1
    return midpoint, center, size


def trial(rng, skew, stat):
    n = rng.randrange(3, 20)
    verts = set(range(n))
    y = {v: rng.randrange(-50, 50) for v in verts}
    tau = F(rng.choice([0, 1, 3, 19]))
    topology = [(rng.randrange(v), v) for v in range(1, n)]
    topology += [tuple(rng.sample(range(n), 2)) for _ in range(rng.randrange(2*n))]
    edges = []
    bad = set()
    for k, (a, b) in enumerate(topology):
        err = rng.choice([0, int(tau), -int(tau), rng.randrange(-1000, 1000)])
        if abs(err) > tau:
            bad.add(k)
        edges.append((a, b, y[a]-y[b]+err, k))
    original = list(edges)
    accumulated = [0] * n
    owner = list(range(n))
    sizes = {v: 1 for v in verts}
    exempt = set(bad)
    depth = 0
    while edges:
        depth += 1
        parts = partition(verts, edges, skew, rng)
        assert len(parts) < len(verts)
        parent = {v: r for r, part in parts.items() for v in part}
        B = rng.choice([1, 2, 8, 32])
        q, next_y, next_sizes, valid = {}, {}, {}, set()
        for r, part in parts.items():
            I = [edge for edge in edges if edge[0] in part and edge[1] in part]
            out = [(a if a in part else b) for a, b, _, _ in edges
                   if (a in part) != (b in part)]
            q.update(l1(part, I))
            mid, center, size = component(part, I, out, sizes, y, tau, q, bad, B, stat)
            next_y[r], next_sizes[r] = mid, size
            valid.update(center)
        for v in range(n):
            accumulated[v] += q[owner[v]]
            owner[v] = parent[owner[v]]
        next_edges = []
        next_bad = set()
        for a, b, c, k in edges:
            if a not in valid or b not in valid:
                exempt.add(k)
            u, v, val = parent[a], parent[b], c-q[a]+q[b]
            if u == v:
                continue
            if k in exempt:
                next_bad.add(k)
            else:
                residual = abs(val-next_y[u]+next_y[v])
                assert 2*residual <= (next_sizes[u]+next_sizes[v])*tau
            next_edges.append((u, v, val, k))
        verts, edges, bad = set(parts), next_edges, next_bad
        sizes, y = next_sizes, next_y
    for a, b, c, k in original:
        if k not in exempt:
            assert abs(c-accumulated[a]+accumulated[b]) <= n*tau
            stat["final_clean"] += 1
    stat.update(graphs=1, depth_sum=depth, edges=len(original))
    stat["max_depth"] = max(stat["max_depth"], depth)


if __name__ == "__main__":
    rng, stats = Random(760512), Counter()
    for i in range(240):
        trial(rng, i % 3 == 0, stats)
    print(dict(stats))
