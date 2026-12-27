"""Independent finite checks of the weighted hitting and two-flow inequalities.
Small fixtures only. This is not an implementation of the asymptotic algorithm.
Python 3.10+, no dependencies. Run normally (assertions enabled).
"""
from random import Random

rng = Random(271828)


def hit(n, forests, charges):
    # Charges and adjusted vertex weights use units of 1/(12 K).
    k = len(forests)
    scale = 12 * k
    w = [0] + [2 * x - 2 * scale for x in charges[1:]]
    par = []
    for edges in forests:
        p = [-1] * (n + 1)
        adj = [[] for _ in p]
        for a, b in edges:
            adj[a].append(b)
            adj[b].append(a)
        for root in range(1, n + 1):
            if p[root] != -1:
                continue
            p[root] = 0
            stack = [root]
            while stack:
                a = stack.pop()
                for b in adj[a]:
                    if b != p[a]:
                        assert p[b] == -1
                        p[b] = a
                        stack.append(b)
        for i in range(1, n + 1):
            w[i] += 12
            w[p[i]] += 12
        par.append(p)

    assert sum(w) == 2 * sum(charges)
    while min(w) < 0:
        v = min(range(n+1), key=w.__getitem__)
        assert v != 0
        p = next(p for p in par if p[v] >= 0 and v not in p)
        d = min(12, -w[v])
        w[p[v]] -= d
        w[v] += d
        p[v] = -1
    assert sum(w) == 2 * sum(charges)
    chosen = {v for v in range(1, n+1) if 3*w[v] >= scale}
    groups = []
    for p in par:
        children = [[] for _ in p]
        for v in range(1, n+1):
            if p[v] == -1:
                assert w[v] == 0
            children[max(0, p[v])].append(v)
        stack = [0]
        g = set()
        while stack:
            v = stack.pop()
            stack.extend(children[v])
            if not v or v in chosen:
                continue
            g.add(v)
            if 3*sum(w[x] for x in g) >= scale:
                groups.append(g)
                g = set()
    while groups:
        v = max(range(1, n+1), key=lambda x: sum(x in a for a in groups))
        chosen.add(v)
        groups = [a for a in groups if v not in a]
    return chosen


def check_hitting():
    tests = sets = targets = 0
    for n in range(2, 10):
        for k in (1, 2, 3, 7, 13):
            for _ in range(50):
                forests = []
                for color in range(k):
                    order = rng.sample(range(1, n+1), n)
                    forests.append([(v, rng.choice(order[:j])) for j, v in
                                    enumerate(order) if j and rng.randrange(8)])
                charges = [0] + [rng.randrange(9*k) if rng.randrange(3) else 0
                                 for _ in range(n)]
                chosen = hit(n, forests, charges)
                tests += 1
                for mask in range(1, 1 << n):
                    s = {v+1 for v in range(n) if mask >> v & 1}
                    inside = sum(a in s and b in s for f in forests for a, b in f)
                    sets += 1
                    if 12*(k*len(s) - inside) < sum(charges[v] for v in s):
                        targets += 1
                        assert chosen & s
    print("hitting: families=%d sets=%d targets=%d" % (tests, sets, targets))


def residual(n, b, edges):
    # Integer Edmonds-Karp. Vertex 0 is the source, n is the sink.
    cap = [[0]*(n+1) for _ in range(n+1)]
    for u, v, x in edges:
        cap[u][v] += x
    for v in range(1, n):
        cap[v][n] = b[v]
    while True:
        pred = [-1]*(n+1)
        pred[0] = 0
        queue = [0]
        for u in queue:
            for v in range(n+1):
                if pred[v] < 0 and cap[u][v]:
                    pred[v] = u
                    queue.append(v)
        if pred[n] < 0:
            return [cap[v][n] for v in range(n)]
        aug, v = 10**12, n
        while v:
            aug = min(aug, cap[pred[v]][v])
            v = pred[v]
        v = n
        while v:
            u = pred[v]
            cap[u][v] -= aug
            cap[v][u] += aug
            v = u


def check_posteriors():
    tests = sets = low = exceptions = 0
    for n in range(3, 9):
        for rep in range(600):
            limit, h = rng.randrange(1, 101), rng.randrange(1, 16)
            den = 8 * limit
            edges = []
            minus = [0]*n
            plus = [0]*n
            for v in range(1, n):
                for u in range(n):
                    if u == v or rng.randrange(2):
                        continue
                    c = rng.randrange(1, 110)
                    y = h*min(c, limit)
                    a = (rng.randrange(2*h+1), y//limit, (5*y+4*limit-1)//(4*limit))[rep % 3]
                    edges.append((u, v, c, y, a))
                    minus[v] += max(10*y-den*a, 0)
                    plus[v] += max(den*a-12*y, 0)
            network = [(u, v, y) for u, v, c, y, a in edges]
            left = residual(n, minus, network)
            p = [x//den for x in left]
            rem = sum(x % den for x in left)
            for v in sorted(range(1, n), key=lambda v: -(left[v] % den)):
                if rem <= h * limit:
                    break
                rem -= left[v] % den
                p[v] += 1
            assert sum(max(0, a-den*b) for a,b in zip(left,p)) <= h*limit
            z = residual(n, [a+den*min(h,b) for a,b in zip(plus,p)], network)
            tests += 1
            for mask in range(2, 1 << n, 2):
                s = {v for v in range(n) if mask >> v & 1}
                cut = [(c, a) for u, v, c, y, a in edges if u not in s and v in s]
                orig = sum(c for c, a in cut)
                rounded = sum(min(h,a) for c,a in cut)+sum(min(h,p[v]) for v in s)
                sets += 1
                if orig >= limit:
                    assert rounded >= h
                else:
                    low += 1
                    zs = sum(z[v] for v in s)
                    assert rounded * den < 13*h*limit + zs
                    if rounded >= 2*h:
                        exceptions += 1
                        assert rounded*den < 6*zs
    print("posterior: graphs=%d sets=%d low=%d high-error=%d" %
          (tests, sets, low, exceptions))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run Python without -O")
    check_hitting()
    check_posteriors()
    print("All finite checks passed.")

