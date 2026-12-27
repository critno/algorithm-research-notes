"""Small exact checks of individual lemmas, not an implementation of the full solver.
Run with Python 3.10 or newer. Only the standard library is needed.
"""
from itertools import combinations, product
from random import Random
from functools import lru_cache

rnd = Random(260318)
count = dict(annuli=0, decreases=0, monge=0, instances=0, rounds=0, tight=0)


def plus(*xs):
    return tuple(map(sum, zip(*xs)))


def apsp(n, edges):
    d = [[(10**30, 0, 0)] * n for _ in range(n)]
    for i in range(n):
        d[i][i] = (0, 0, 0)
    for a, b in edges:
        d[a][b] = edges[a, b]
    for k, i, j in product(range(n), repeat=3):
        a, b = d[i][k], d[k][j]
        d[i][j] = min(d[i][j], (a[0]+b[0], a[1]+b[1], a[2]+b[2]))
    assert all(d[i][i] == (0, 0, 0) for i in range(n))
    return d


def check_circle(bits):
    assert sum(x != y for x, y in zip(bits, bits[1:]+bits[:1])) <= 2


def check_box(rows, cols, get):
    for i, j in zip(rows, rows[1:]):
        for a, b in zip(cols, cols[1:]):
            assert plus(get(i, a), get(j, b)) <= plus(get(i, b), get(j, a))
    count["monge"] += 1


def internal_rectangles(d, rows, cols):
    # Verify the stable rank construction as well as actual entry coverage.
    order = rows[:]
    ranks = []
    for a, b in zip(cols, cols[1:]):
        order.sort(key=lambda i: d[i][a][0] - d[i][b][0])
        ranks.append({i: r for r, i in enumerate(order)})
    seen = set()

    def rec(ts, l, r):
        if not ts:
            return
        good = [i for i in ts if len({z[i] for z in ranks[l:r-1]}) <= 1]
        if r > l+1:
            good.sort(key=ranks[l].get)
        check_box(good, cols[l:r], lambda i, j: (d[i][j][0],))
        for a, b in product(good, cols[l:r]):
            assert (a, b) not in seen
            seen.add((a, b))
        rest = [i for i in ts if i not in good]
        if rest:
            mid = (l+r)//2
            rec(rest, l, mid)
            rec(rest, mid, r)

    rec(rows, 0, len(cols))
    assert len(seen) == len(rows)*len(cols)


def annulus():
    q, h = rnd.randrange(3, 9), rnd.randrange(3, 5)
    n = q*h
    p = [rnd.randrange(-6, 7) for _ in range(n)]
    edges = {}

    def link(u, v, w):
        for a, b, k in ((u, v, w), (v, u, -w)):
            edges[a, b] = (p[b]-p[a]+rnd.randrange(5), 1, k)

    for i in range(n):
        j = i+1 if (i+1) % q else i+1-q
        link(i, j, int(j < i))
        if i+q < n:
            link(i, i+q, 0)
            if rnd.randrange(2):
                link(i, j+q, int(j < i))
    first, last = list(range(q)), list(range(n-q, n))
    d = apsp(n, edges)
    count["annuli"] += 1
    for step in range(5):
        windows = []
        for i in first:
            ends = sorted(j+q*d[i][x][2] for j, x in enumerate(last))
            assert ends[-1]-ends[0] == q-1
            windows.append(ends[0])
        assert windows == sorted(windows) and windows[-1] <= windows[0]+q
        for i, j in combinations(first, 2):
            common = list(range(windows[j], windows[i]+q))
            check_box([i, j], common, lambda r, y: d[r][last[y % q]])
        internal_rectangles(d, list(range(q, n-q)), last)
        for i, j in combinations(range(n), 2):
            diff = [d[i][x][0]-d[j][x][0] for x in last]
            for val in set(diff):
                check_circle([z <= val for z in diff])
        cand = [(i, j) for i, j in edges if edges[i, j][0] > p[j]-p[i]]
        if not cand:
            break
        u, v = rnd.choice(cand)
        edges[u, v] = (p[v]-p[u], 1, edges[u, v][2])
        nxt = apsp(n, edges)
        for i in range(n):
            for j in range(n):
                assert nxt[i][j] == min(d[i][j], plus(d[i][u], edges[u, v], d[v][j]))
            for hole in (first, last):
                check_circle([nxt[i][j] < d[i][j] for j in hole])
        d = nxt
        count["decreases"] += 1

def vertices(n, w):
    # Every vertex has a spanning set of tight differences.
    seen = set()
    for tree in combinations(w, n-1):
        p = {0: 0}
        for _ in range(n-1):
            for a, b in tree:
                if a in p:
                    p[b] = p[a]+w[a, b]
                elif b in p:
                    p[a] = p[b]-w[a, b]
        if len(p) == n and p[0] == 0 and all(p[b]-p[a] <= v for (a,b),v in w.items()):
            seen.add(tuple(p[i] for i in range(n)))
    assert seen
    return seen


def grid_trial():
    n, N = 5, 16
    edges = [(i, (i+1) % n) for i in range(n)]+[(0, 2), (0, 3)]
    w = {(a,b): rnd.randrange(5) for x,y in edges for a,b in ((x,y),(y,x))}
    b = [rnd.choice((-1, 1))*rnd.randrange(1, 7)*N**rnd.choice([0, 3, 10, 25])
         for _ in range(n-1)]
    b.append(-sum(b))
    part = list(range(n))
    visits = 0
    count["instances"] += 1
    true_face = None
    for _ in range(n):
        A = max(map(abs, b))
        if not A:
            break
        z = [(1 if v >= 0 else -1)*(abs(v)*N**8//A) for v in b]
        a = max(range(n), key=lambda i: abs(b[i]))
        visits += sum(abs(v)*N**8 >= A for v in b)
        z[a] -= sum(z)
        assert sum(abs(x*N**8-A*y) for x,y in zip(b,z)) <= 2*(N-1)*A
        pts = vertices(n, w)
        opt = min(sum(x*y for x,y in zip(b,p)) for p in pts)
        face = {p for p in pts if sum(x*y for x,y in zip(b,p)) == opt}
        if true_face is not None:
            assert face == true_face
        true_face = face
        d = apsp(n, {e:(v,1,0) for e,v in w.items()})

        @lru_cache(None)
        def solve(amounts):
            if not any(amounts):
                return 0, ()
            plans = []
            for i, j in product(range(n), repeat=2):
                if amounts[i] > 0 > amounts[j]:
                    f = min(amounts[i], -amounts[j])
                    rem = list(amounts)
                    rem[i] -= f
                    rem[j] += f
                    cost, plan = solve(tuple(rem))
                    plans.append((cost+f*d[i][j][0], plan+((i,j,f),)))
            return min(plans)

        cost, plan = solve(tuple(z))
        assert cost == -min(sum(x*y for x,y in zip(z,p)) for p in pts)
        old = w.copy()
        for i, j, f in plan:
            if f <= N:
                continue
            assert all(p[j]-p[i] == d[i][j][0] for p in face)
            count["tight"] += 1
            u = i
            while u != j:
                v = next(v for v in range(n) if (u,v) in old and
                         plus((old[u,v],1,0), d[v][j]) == d[u][j])
                if part[u] != part[v]:
                    x, y = part[u], part[v]
                    b[x] += b[y]
                    b[y] = 0
                    part = [x if i == y else i for i in part]
                    w[v,u] = -old[u,v]
                u = v
        assert max(map(abs,b))*N**4 <= A
        count["rounds"] += 1
    assert not any(b) and visits <= 3*(2*n-1)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    for _ in range(55):
        annulus()
    for _ in range(120):
        grid_trial()
    print("PASS", count)

