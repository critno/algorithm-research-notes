"""Exhaust small integer boxes. Use explicit reachability, not offline trees."""
from collections import Counter
from itertools import product
from random import Random
from check_prefix import net
from check_price import canonical


def reach(n, edges):
    masks = [1 << i for i in range(n)]
    for i, j in edges:
        masks[i] |= 1 << j
    for i in range(n):
        for j in range(n):
            if masks[j] >> i & 1:
                masks[j] |= masks[i]
    return masks


def optimize(n, edges, caps, w, b):
    opt = []
    best = None
    for z in product(*(range(t+1) for t in caps)):
        if net(n, edges, z) != b:
            continue
        c = sum(t*x for t,x in zip(w,z))
        if best is None or c < best:
            best, opt = c, []
        if best == c:
            opt.append(z)
    assert opt
    root = [(0, j+1) for j in range(n)]
    ar = [(i+1, j+1) for i,j in edges] + root
    p = canonical(n+1, ar, caps+[1]*n, w+[0]*n, opt[0]+(0,)*n)[1:]
    return p, opt


def test(rng, cnt):
    n = rng.randint(2, 5)
    m = rng.randint(n, 7)
    edges = [tuple(rng.sample(range(n), 2)) for _ in range(m)]
    caps = [rng.choice([1, 1, 2, 3]) for _ in edges]
    x = [rng.randint(0, u) for u in caps]
    b = net(n, edges, x)
    w = [rng.choice([-1, 0, 1])*rng.choice([1, 5, 1000000]) for _ in edges]
    p, opts = optimize(n, edges, caps, w, b)
    cnt["boxes"] += 1
    cnt["optimal_vertices_or_points"] += len(opts)
    residual = []
    for (i,j), u, z, c in zip(edges, caps, x, w):
        if z < u:
            residual.append((i,j,u-z,c))
        if z:
            residual.append((j,i,z,-c))
    labels = []
    for a, (i,j,u,c) in enumerate(residual):
        th = max(v for _,_,v,_ in residual if v <= u and
                 sum(t for _,_,t,_ in residual if t < v) < u)
        r = reach(n, ((i0,j0) for i0,j0,v,_ in residual if v >= th))
        neg = [0]
        if r[j] >> i & 1:
            neg += [-z for h,(s,t,v,z) in enumerate(residual)
                    if h != a and v >= th and r[i] >> s & 1 and r[t] >> i & 1]
        h = max(0,c,(n-1)*max(neg))
        labels.append((i,j,h))
        assert p[i]-p[j] <= h
        cnt["bounds"] += 1
        cnt["negative_slack"] += p[i]-p[j] > c
    seen = set()
    for t in sorted({0} | {h for _,_,h in labels}):
        r = reach(n, ((i,j) for i,j,h in labels if h <= t))
        rep = [min(j for j in range(n) if r[i] >> j & 1 and r[j] >> i & 1)
               for i in range(n)]
        if tuple(rep) in seen:
            continue
        seen.add(tuple(rep))
        names = sorted(set(rep))
        k = len(names)
        ids = [names.index(a) for a in rep]
        H = (n-1)*t
        assert all(abs(p[i]-p[j]) <= H for i,j in enumerate(rep))
        arcs = [(ids[i],ids[j]) for i,j in edges]
        pi,_ = optimize(k, arcs, caps, w, net(k, arcs, x))
        assert all(abs(pi[h]-p[names[h]]) <= 2*k*H for h in range(k))
        cnt["quotients"] += 1
        for e, ((i,j),(a,b0)) in enumerate(zip(edges,arcs)):
            s = w[e]-pi[a]+pi[b0]
            rr = w[e]-p[i]+p[j]
            assert abs(s-rr) <= (4*k+2)*H
            if abs(s) > 2*k*H:
                assert all(y[e] == (0 if s > 0 else caps[e]) for y in opts)
                cnt["fixed"] += 1
                cnt["fixed_positive_H"] += H > 0
            else:
                assert abs(rr) <= (6*k+2)*H


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    r, c = Random(61027), Counter()
    for _ in range(1200):
        test(r,c)
    print(dict(c))
