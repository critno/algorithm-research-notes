"""Small exact checks for 01-SY-I and 02-restore. Python 3.11, standard library."""

from fractions import Fraction as F
from itertools import combinations
from random import Random
from collections import Counter


rng = Random(20261227)
counts = Counter()


def zero(n):
    return [F(0)] * n


def bfs(n, edges, balance):
    """Enumerate nonnegative basic flows by leaf elimination on forests."""
    result = set()
    for count in range(min(n, len(edges) + 1)):
        for idx in combinations(edges, count):
            inc = [set() for _ in range(n)]
            for e in idx:
                u, v = edges[e]
                inc[u].add(e)
                inc[v].add(e)
            b = balance.copy()
            x = {e: F(0) for e in edges}
            todo = [u for u in range(n) if len(inc[u]) == 1]
            used = 0
            while todo:
                u = todo.pop()
                if not inc[u]:
                    continue
                e = inc[u].pop()
                v, w = edges[e]
                other = w if v == u else v
                x[e] = b[u] if u == v else -b[u]
                b[other] += b[u]
                b[u] = F(0)
                inc[other].remove(e)
                used += 1
                if len(inc[other]) == 1:
                    todo.append(other)
            if used == count and not any(b) and min(x.values(), default=0) >= 0:
                result.add(tuple(x.items()))
    assert result
    return [dict(row) for row in sorted(result)]


def residual(edges, cost, x):
    for e, (u, v) in edges.items():
        yield u, v, cost[e]
        if x[e]:
            yield v, u, -cost[e]


def solve(n, edges, vertices, cost):
    obj = [sum(cost[e] * x[e] for e in edges) for x in vertices]
    best = min(obj)
    opt = [x for x, val in zip(vertices, obj) if val == best]
    arcs = list(residual(edges, cost, rng.choice(opt)))
    # Artificial large super-source labels permit arbitrary shifts on components.
    d = [F(rng.randrange(-4, 5) * 10**47) for _ in range(n)]
    for _ in range(n):
        for u, v, w in arcs:
            d[v] = min(d[v], d[u] + w)
    p = [-t for t in d]
    check_price(edges, cost, opt, p)
    return opt, p


def check_price(edges, cost, opt, p):
    for x in opt:
        for u, v, w in residual(edges, cost, x):
            assert p[u] - p[v] <= w


def shrink(z, bound):
    order = sorted(range(len(z)), key=z.__getitem__)
    y = zero(len(z))
    for u, v in zip(order, order[1:]):
        g = z[v] - z[u]
        counts["clipped gaps"] += g > bound
        y[v] = y[u] + min(bound, g)
    return y


def best_tree(n, edges, c, k):
    """Exhaustive substitute for rank fitting on connected or disconnected graphs."""
    best = None
    a = len(edges)
    for r in range(min(n - 1, a), -1, -1):
        for idx in combinations(edges, r):
            adj = [[] for _ in range(n)]
            for e in idx:
                u, v = edges[e]
                adj[u].append((v, -c[e]))
                adj[v].append((u, c[e]))
            seen = set()
            q = zero(n)
            used = 0
            for root in range(n):
                if root in seen:
                    continue
                stack = [root]
                seen.add(root)
                while stack:
                    u = stack.pop()
                    for v, delta in adj[u]:
                        if v not in seen:
                            q[v] = q[u] + delta
                            seen.add(v)
                            stack.append(v)
                            used += 1
            if used != r:
                continue
            d = {e: c[e] - q[u] + q[v] for e, (u, v) in edges.items()}
            record = sorted(d, key=lambda e: -abs(d[e]))
            tau = abs(d[record[k]]) if k < a else F(0)
            if best is None or best[0] > tau:
                best = (tau, q, d, record)
        if best is not None:
            return best
    raise AssertionError("no forest")


def restrict(edges, vertices, removed):
    return ({e: pair for e, pair in edges.items() if e not in removed},
            [x for x in vertices if not any(x[e] for e in removed)])


def two_prices(n, edges, vertices, c, k):
    N = n + len(edges) + 64
    original = edges
    opt, _ = solve(n, edges, vertices, c)
    history = []
    batches = 0
    while True:
        tau, q, d, record = best_tree(n, edges, c, k)
        a = {e: d[e] if e in record[:k] else F(0) for e in edges}
        _, h = solve(n, edges, vertices, a)
        price = [q[i] + h[i] for i in range(n)]
        if not tau:
            break
        before = len(edges)
        batches += 1
        for i, t in enumerate((tau, tau / N**5)):
            if i:
                w = {e: c[e] - price[u] + price[v] for e, (u, v) in edges.items()}
                assert all(-tau <= r <= (4 * N**2 + 1) * tau for r in w.values())
                a = {e: F(-(-r // t)) for e, r in w.items()}
                _, h = solve(n, edges, vertices, a)
                price = [price[j] + t * h[j] for j in range(n)]
            slack = {e: (a[e] - h[u] + h[v]) * (t if i else 1)
                     for e, (u, v) in edges.items()}
            assert all(s <= N * t or all(not x[e] for x in opt)
                       for e, s in slack.items())
            removed = {e for e, s in slack.items() if s > 4 * N**2 * t}
            counts["D" + str(i)] += len(removed)
            history.append((edges, price, t))
            edges, vertices = restrict(edges, vertices, removed)
        # Exact best-forest fitting here gives tau <= N * r_(k+1) for every y.
        assert before - len(edges) >= k + 1
    counts["batches"] += batches
    counts["multiple batches"] += batches >= 2
    check_price(edges, c, opt, price)
    for old, p, t in reversed(history):
        z = shrink([price[i] - p[i] for i in range(n)], (N + 1) * t)
        price = [p[i] + z[i] for i in range(n)]
        check_price(old, c, opt, price)
    check_price(original, c, opt, price)


def prefix(n, edges, vertices, c):
    N = n + len(edges) + 64
    opt, _ = solve(n, edges, vertices, c)
    bits = max(abs(x).bit_length() for x in c.values())
    p = zero(n)
    for j in range(bits, -1, -1):
        a = {e: c[e] // (2**j) for e in edges}
        small = {e: a[e] - 2 * (p[u] - p[v]) for e, (u, v) in edges.items()}
        assert all(-1 <= t < 2 * N and t.denominator == 1 for t in small.values())
        current, h = solve(n, edges, vertices, small)
        p = [2 * p[i] + h[i] for i in range(n)]
        check_price(edges, a, current, p)
        removed = {e for e, (u, v) in edges.items() if a[e] - p[u] + p[v] >= N}
        assert all(not x[e] for e in removed for x in opt)
        counts["prefix deletions"] += len(removed)
        counts["prefix levels"] += 1
        edges, vertices = restrict(edges, vertices, removed)
    assert all(x in opt for x in current)


def unit_demand_test():
    # Two vertices with a zero cycle. Both flow directions may be strictly positive.
    # Source 2 supplies two units. All four caps equal 3.
    for i in range(-5, 6):
        for j in range(-5, 6):
            for k in range(-5, 6):
                edges = [(2, 0, i), (2, 1, j), (0, 1, k), (1, 0, -k)]
                d = [min(i, j-k), min(j, i+k), 0]
                for a in range(3):
                    for b in range(4):
                        f = [a, 2-a, b, 1+b-a]
                        if not 0 <= f[3] <= 3:
                            continue
                        value = sum(w * x for (_, _, w), x in zip(edges, f))
                        assert value >= sum(d)
                        if value == sum(d):
                            assert all(x == 0 or d[v] - d[u] == w
                                       for (u, v, w), x in zip(edges, f))
                            counts["unit demand optima"] += 1


if __name__ == "__main__":
    for seed in range(220):
        n = rng.randrange(2, 7)
        edges = {e: tuple(sorted(rng.sample(range(n), 2))) for e in range(rng.randrange(3, 10))}
        b = zero(n)
        for u, v in edges.values():
            f = F(rng.randrange(4), rng.randrange(1, 6))
            b[u] += f
            b[v] -= f
        vertices = bfs(n, edges, b)
        c = {e: F(rng.randrange(-3, 4) * 10**rng.choice([0, 0, 12, 28, 55]),
                  rng.randrange(1, 5)) for e in edges}
        k = 1 + seed % 2
        two_prices(n, edges, vertices, c, k)
        prefix(n, edges, vertices, {e: rng.randint(-10**7, 10**7) for e in edges})
        counts["DAGs"] += 1
    unit_demand_test()
    print(dict(sorted(counts.items())))
