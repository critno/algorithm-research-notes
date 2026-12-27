"""Deterministic finite tests for note 03. No dynamic data structures."""
import random
from itertools import product


def net(n, arcs, f):
    ans = [0] * n
    for (i, j), x in zip(arcs, f):
        ans[i] += x
        ans[j] -= x
    return ans


def scale(n, arcs, b, caps, costs, f, C, *, measurement=False, multiplier=1):
    prec = 1
    target = 4000*n*n*n if measurement else 8*n*n
    while prec < target*multiplier:
        prec *= 2
    p = [0]*n
    z = f.copy()
    scale_cost = [c*prec for c in costs]
    groups = {}
    for e, ij in enumerate(arcs):
        if ij[0] == ij[1]:
            continue
        groups.setdefault(ij, []).append(e)
    flow = {ij: sum(z[e] for e in g) for ij, g in groups.items()}

    def bounds(i, j):
        g = groups[i, j]
        t = p[i]-p[j]
        lo = sum(caps[e] for e in g if scale_cost[e] < t)
        hi = sum(caps[e] for e in g if scale_cost[e] <= t)
        return lo, hi

    eps = C*prec
    while eps > C:
        eps //= 2
        excess = b.copy()
        for i, j in groups:
            lo, hi = bounds(i, j)
            flow[i, j] = v = min(hi, max(lo, flow[i, j]))
            excess[i] -= v
            excess[j] += v
        order = list(range(n))
        rel = [0]*n
        while any(excess):
            v = next(a for a in order if excess[a] > 0)
            for i, j in groups:
                if v not in (i, j):
                    continue
                lo, hi = bounds(i, j)
                diff = (lo-flow[i, j]) if v == i else (flow[i, j]-hi)
                if diff <= 0:
                    continue
                u = j if v == i else i
                assert order.index(v) < order.index(u)
                t = min(diff, excess[v])
                excess[v] -= t
                excess[u] += t
                flow[i, j] += t if v == i else -t
                break
            else:
                rel[v] += 1
                assert rel[v] <= 3*(n-1)+1
                p[v] += eps
                order.remove(v)
                order.insert(0, v)
        for ij, g in groups.items():
            rest = flow[ij]
            for e in sorted(g, key=lambda x: costs[x]):
                z[e] = min(caps[e], rest)
                rest -= z[e]
            assert not rest
        for e, (i, j) in enumerate(arcs):
            if i == j:
                z[e] = caps[e] if costs[e] < 0 else 0
            r = scale_cost[e]-p[i]+p[j]
            assert (not z[e] or r <= eps) and (z[e] == caps[e] or r >= -eps)
        assert net(n, arcs, z) == b
    if measurement:
        return p, z, prec
    return [scale_cost[e]-p[i]+p[j] for e, (i,j) in enumerate(arcs)], prec


def trial(rng):
    n = rng.randint(2, 6)
    m = rng.randint(n, 10)
    t = rng.randrange(n)
    k = n-t
    arcs = [(x, rng.randrange(x)) for x in range(1, n)]
    arcs += [tuple(rng.sample(range(n), 2)) for _ in range(m-n+1)]
    cost = [rng.randint(-1, 1) if x < t else rng.choice([0,0,-1,1])*rng.randint(10**5,10**6) for x in range(m)]
    price = [rng.randint(-10**15, 10**15) for _ in range(n)]
    c = [cost[e]+price[i]-price[j] for e,(i,j) in enumerate(arcs)]
    a = [0]*n
    for e, (i,j) in enumerate(arcs[:n-1]):
        a[i] = a[j]+c[e]
    w = [c[e]-a[i]+a[j] for e,(i,j) in enumerate(arcs)]
    C = max(map(abs,w))
    if C <= 16*n*k*k:
        return (0,0,0)
    caps = [rng.randint(1,3) for _ in range(m)]
    opts = [([u] if r < 0 else [0] if r > 0 else list(range(u+1))) for u,r in zip(caps,cost)]
    f = [rng.choice(g) for g in opts]
    b = net(n, arcs, f)
    Q = [(max(0,i-t), max(0,j-t)) for i,j in arcs]
    s, prec = scale(k,Q,net(k,Q,f),caps,w,f,C)
    T = max(C,(k-1)*C+2*k*n*prec)
    fixes = [(e,0 if q > 0 else caps[e]) for e,q in enumerate(s) if abs(q) > T]
    assert fixes
    count = 0
    for y in product(*opts):
        if net(n,arcs,y) == b:
            assert all(y[e] == z for e,z in fixes)
            count += 1
    return 1, count, len(fixes)


if __name__ == '__main__':
    gen = random.Random(27122026)
    print(tuple(map(sum,zip(*(trial(gen) for _ in range(2500))))))
