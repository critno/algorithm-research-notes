"""Finite exact tests for barrier.md.  Python 3.9+, standard library only."""
from fractions import Fraction as F
from itertools import product


def X(i, j):
    return ("grid", i, j)


def S(i):
    return X(i, 0)


def T(j):
    return X(0, j)


def network(s, shortcut):
    # Each record is (tail, head, cost, capacity, imbalance switch).
    arcs = []

    def add(a, b, c, cap=1, switch=None):
        arcs.append((a, b, c, F(cap), switch))

    q = s + 1
    scale = 1 if shortcut else q
    for i in range(1, s + 1):
        for j in range(1, s + 1):
            a, b = X(i, j - 1), X(i, j)
            w = scale * (q - i + (j == 1))
            add(a, b, w)
            add(b, X(i - 1, j), 0 if i > 1 else scale * q * (s - j))
            if not shortcut:
                x, y = ("p", i, j), ("q", i, j)
                add(a, x, w - i - 1)
                add(x, y, 1, F(1 + i * s + j, 3 + i + j * j), (i - 1) * s + j - 1)
                add(y, b, 0)
    if shortcut:
        for i in range(2, s + 1):
            add(S(i), S(i - 1), 0)
            add(T(i - 1), T(i), 0)
        add(S(1), "u", 0)
        add("v", T(1), 0)
        add("v", "u", 0, F(5, 7), 0)
        add(S(1), "o", q * s + 2)
        add("o", T(1), 0)
    return arcs


def residual(arcs, bits):
    vertices = {v for arc in arcs for v in arc[:2]}
    balance = {v: F(0) for v in vertices}
    prescribed = balance.copy()
    edges = []
    for a, b, w, cap, switch in arcs:
        if switch is not None:
            prescribed[a] = cap * bits[switch]
            prescribed[b] = -cap * bits[switch]
        flow = cap if switch is not None and bits[switch] else F(0)
        assert 0 <= flow <= cap
        balance[a] += flow
        balance[b] -= flow
        if flow < cap:
            edges.append((a, b, w))
        if flow > 0:
            edges.append((b, a, -w))
    assert balance == prescribed
    return vertices, edges


def shortest(vertices, edges, source=None):
    # source=None adds a zero-length arc to every vertex to check optimality.
    d = {a: 0 for a in vertices} if source is None else {source: 0}
    for _ in vertices:
        changed = False
        for a, b, c in edges:
            if a in d and (b not in d or d[b] > d[a] + c):
                d[b] = d[a] + c
                changed = True
        if not changed:
            return d
    raise AssertionError("negative residual cycle")


def matrix(arcs, bits, s):
    v, e = residual(arcs, bits)
    shortest(v, e)
    rows = [shortest(v, e, S(i)) for i in range(1, s + 1)]
    return tuple(tuple(d[T(j)] for j in range(1, s + 1)) for d in rows)


def mixed(d):
    return tuple(a[j + 1] + b[j] - a[j] - b[j + 1]
                 for a, b in zip(d, d[1:]) for j in range(len(a) - 1))


def check_shortcut(s):
    arcs = network(s, True)
    old, new = (matrix(arcs, [bit], s) for bit in (0, 1))
    assert all(old[i - 1][j - 1] == 1 + s * (s + 1) - i * j
               for i in range(1, s + 1) for j in range(1, s + 1))
    assert all(x == 0 for row in new for x in row)
    assert set(mixed(old)) == {1} and set(mixed(new)) == {0}
    return len(mixed(old))


def check_batch(s):
    arcs = network(s, False)
    answers = set()
    q = s + 1
    for bits in product((0, 1), repeat=s * s):
        d = matrix(arcs, bits, s)
        assert min(mixed(d)) > 0
        decoded = []
        for i, row in enumerate(d, 1):
            previous = q * (1 + q * s)
            for value in row:
                delta, rem = divmod(value - previous, i)
                assert rem == 0
                decoded.append(delta + q + 1)
                previous = value
        assert tuple(decoded) == bits
        answers.add(d)
    assert len(answers) == 2 ** (s * s)
    assert set(mixed(matrix(arcs, [0] * (s * s), s))) == {q + 1}
    assert set(mixed(matrix(arcs, [1] * (s * s), s))) == {q}
    return len(answers)


def check_diamond(levels):
    # Construct the graph, then obtain flow by ordinary shortest augmentations.
    # Internal vertex r*2 and r*2+1 are the terminals of the level-r network.
    arcs = [(0, 1, 1, 1)]
    for r in range(1, levels + 1):
        p, t = 2 * r, 2 * r + 1
        a, b = p - 2, t - 2
        m = 2 ** (r - 1)
        arcs.extend([(p, a, 0, m), (b, t, 0, m), (p, b, 2*m, m), (a, t, 2*m, m)])
    p, t = 2 * levels, 2 * levels + 1
    vertices = range(t + 1)
    flow = [0] * len(arcs)
    snapshots = []
    for x in range(2 ** levels + 1):
        labels = []
        balance = [0] * len(vertices)
        for k, (a, b, cost, cap) in enumerate(arcs):
            f = flow[k]
            assert 0 <= f <= cap
            balance[a] += f
            balance[b] -= f
            if f < cap:
                labels.append((a, b, cost, k, 1))
            if f:
                labels.append((b, a, -cost, k, -1))
        assert balance == [0] * p + [x, -x]
        assert sum(f * arc[2] for f, arc in zip(flow, arcs)) == x*x
        edges = [e[:3] for e in labels]
        shortest(vertices, edges)
        d = shortest(vertices, edges, p)
        if x == 2 ** levels:
            assert t not in d
            break
        assert d[t] == 2*x + 1
        snapshots.append(edges)
        queue = [p]
        pred = {p: None}
        for u in queue:
            for a, b, cost, k, sign in labels:
                if a == u and b not in pred and d[b] == d[u] + cost:
                    queue.append(b)
                    pred[b] = (u, k, sign)
        u = t
        while u != p:
            u, k, sign = pred[u]
            flow[k] += sign
    return snapshots


def check_two_by_two():
    # Replace all four horizontal steps with whole residual graphs.
    s, levels = 2, 2
    snapshots = check_diamond(levels)
    q, c = s + 1, 2 * len(snapshots)
    matrices = set()
    for xs in product(range(len(snapshots)), repeat=s*s):
        edges = []
        for i in range(1, s + 1):
            for j in range(1, s + 1):
                x = xs[(i-1) * s + j-1]
                w = c * (q - i + (j == 1))
                p = 2 * levels
                edges.extend([(X(i, j-1), (i, j, p), w - 1),
                              ((i, j, p+1), X(i, j), 0),
                              (X(i, j), X(i-1, j), c*q*(s-j) if i == 1 else 0)])
                for a, b, cost in snapshots[x]:
                    edges.append(((i,j,a), (i,j,b), cost))
        vertices = {u for e in edges for u in e[:2]}
        shortest(vertices, edges)
        rows = [shortest(vertices, edges, S(i)) for i in range(1, s+1)]
        d = tuple(tuple(row[T(j)] for j in range(1, s+1)) for row in rows)
        assert min(mixed(d)) > 0
        for i in range(1, s+1):
            for j in range(1, s+1):
                start = (i - 1) * s
                assert d[i-1][j-1] == c * (1 + q*s - i*j) + 2 * sum(xs[start:start+j])
        matrices.add(d)
    assert len(matrices) == 4 ** 4
    return len(matrices)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print("PASS single flip, changed adjacent slacks:", [check_shortcut(s) for s in (2, 3, 5, 9)])
    print("PASS independent balances, distinct matrices:", [check_batch(s) for s in (2, 3)])
    print("PASS diamond, consecutive marginals:", [len(check_diamond(r)) for r in (0, 1, 3, 6)])
    print("PASS 2x2 diamond grid, distinct matrices:", check_two_by_two())
