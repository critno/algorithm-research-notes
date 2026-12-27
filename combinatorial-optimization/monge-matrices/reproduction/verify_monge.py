"""Deterministic online rectangle minimum on a finite Monge entry oracle.

Zero-based CLOSED intervals. Prices are scalars, None disables one coordinate.
Entries can be exact scalars or pairs (penalty, cost) with a scalar cost offset.
Run with Python 3.10+ and assertions enabled for the small differential tests.
"""
from itertools import combinations, product
from random import Random


class Node:
    def __init__(self, lo, hi):
        self.lo, self.hi = lo, hi
        self.h = (hi - lo).bit_length()
        self.slots = [None] * self.h
        self.cut = -1                 # last index where the left child wins
        self.live = False
        self.child = ()
        if lo < hi:
            mid = (lo + hi) // 2
            self.child = (Node(lo, mid), Node(mid + 1, hi))

    def postorder(self):
        for a in self.child:
            yield from a.postorder()
        yield self

    def cover(self, lo, hi):
        if self.hi < lo or hi < self.lo:
            return
        if lo <= self.lo and self.hi <= hi:
            yield self
        else:
            for a in self.child:
                yield from a.cover(lo, hi)

    def partial(self, lo, hi):
        """Partially intersected nodes in children-first order."""
        if self.hi < lo or hi < self.lo or (lo <= self.lo and self.hi <= hi):
            return
        for a in self.child:
            yield from a.partial(lo, hi)
        yield self


def shift(value, amount):
    if isinstance(value, tuple):
        return value[0], value[1] + amount
    return value + amount


def slot(u, v):
    if u.h >= v.h:
        return u.slots, v.h - 1
    return v.slots, u.h - 1


class OnlineMonge:
    def __init__(self, entry, a, b):
        assert len(a) and len(b)
        self.entry = entry
        self.price = (list(a), list(b))
        self.root = tuple(Node(0, len(x) - 1) for x in self.price)
        for side in (0, 1):
            for u in self.root[side].postorder():
                self._switch(side, u)
        for u in self.root[0].postorder():
            for v in self._partners(0, u):
                self._fill(u, v, 0)

    def _env(self, side, u, t):
        while u.child:
            u = u.child[t > u.cut]
        x = u.lo
        z = self.entry(t, x) if side else self.entry(x, t)
        return shift(z, self.price[side][x])

    def _switch(self, side, u):
        if not u.child:
            u.live = self.price[side][u.lo] is not None
            return
        a, b = u.child
        u.live = a.live or b.live
        end = self.root[1 - side].hi
        if not a.live or not b.live:
            u.cut = end if a.live else -1
            return
        lo, hi = -1, end + 1
        while hi - lo > 1:
            m = (lo + hi) // 2
            if self._env(side, a, m) <= self._env(side, b, m):
                lo = m
            else:
                hi = m
        u.cut = lo

    def _partners(self, side, u):
        v = self.root[1 - side]
        while v.lo <= u.cut < v.hi:
            if u.lo <= v.cut < u.hi:
                yield v
            v = v.child[u.cut > v.child[0].hi]

    def _lookup(self, u, v):
        while u.live and v.live:
            if not u.child and not v.child:
                return u.lo, v.lo
            if u.child and not (v.lo <= u.cut < v.hi):
                u = u.child[v.lo > u.cut]
            elif v.child and not (u.lo <= v.cut < u.hi):
                v = v.child[u.lo > v.cut]
            else:
                array, k = slot(u, v)
                tag_u, tag_v, ij = array[k]
                assert tag_u is u and tag_v is v, "stale slot"
                return ij
        return None

    def _score(self, ij):
        i, j = ij
        return shift(self.entry(i, j), self.price[0][i] + self.price[1][j]), i, j

    def _best(self, candidates):
        return min((self._score(t) for t in candidates if t is not None), default=None)

    def _fill(self, u, v, side):
        if side:
            ans = self._best(self._lookup(u, y) for y in v.child)
        else:
            ans = self._best(self._lookup(x, v) for x in u.child)
        assert ans is not None
        array, k = slot(u, v)
        array[k] = (u, v, ans[1:])     # stale slots deliberately left alone

    def assign(self, side, index, price):
        """side = 0 for rows or 1 for columns. Assign None to disable."""
        assert side in (0, 1) and 0 <= index < len(self.price[side])
        self.price[side][index] = price
        root = self.root[side]
        leaf = next(root.cover(index, index))
        self._switch(side, leaf)
        path = list(root.partial(index, index))
        for u in path:
            self._switch(side, u)
        for u in path:
            for v in self._partners(side, u):
                if side:
                    self._fill(v, u, 1)
                else:
                    self._fill(u, v, 0)

    def add(self, side, index, delta):
        old = self.price[side][index]
        assert old is not None
        self.assign(side, index, old + delta)

    def query(self, top, bottom, left, right):
        """Return (minimum, i, j) or None if no enabled pair exists."""
        rows, cols = self.root
        if top > bottom or left > right:
            return None
        assert 0 <= top <= bottom <= rows.hi and 0 <= left <= right <= cols.hi
        js = list(cols.cover(left, right))
        return self._best(self._lookup(u, v) for u in rows.cover(top, bottom) for v in js)

    def after_rectangle_add(self, top, bottom, left, right):
        """Optional. Call once AFTER externally adding a constant to this rectangle.
        The updated entry oracle must still be Monge; no other changes may intervene.
        """
        xs = list(self.root[0].partial(top, bottom))
        ys = list(self.root[1].partial(left, right))
        for u in xs:
            self._switch(0, u)
        for v in ys:
            self._switch(1, v)
        pairs = [(u, v) for u in xs for v in self._partners(0, u)]
        pairs.extend((u, v) for v in ys for u in self._partners(1, v))
        # Duplicates are harmless. No hash table is needed.
        pairs.sort(key=lambda z: z[0].h + z[1].h)
        for u, v in pairs:
            self._fill(u, v, 0)


def intervals(n):
    return [(i, j) for i in range(n) for j in range(i, n)]


def brute(matrix, a, b, x, y, z, w):
    answers = []
    for i in range(x, y + 1):
        for j in range(z, w + 1):
            if a[i] is None or b[j] is None:
                continue
            value = matrix[i][j]
            if isinstance(value, tuple):
                val = value[0], value[1] + a[i] + b[j]
            else:
                val = value + a[i] + b[j]
            answers.append((val, i, j))
    return min(answers, default=None)


def monge(matrix):
    r, c = len(matrix), len(matrix[0])
    return all(matrix[i][j] + matrix[i+1][j+1] <= matrix[i][j+1] + matrix[i+1][j]
               for i in range(r-1) for j in range(c-1))


def tests():
    rng = Random(20261227)
    counts = dict(states=0, rectangles=0, slots=0, points=0, rect_adds=0)

    def check():
        counts["states"] += 1
        rows, cols = ds.root
        assert sum(n.h for t in ds.root for n in t.postorder()) <= 4*(len(a)+len(b))
        # Audit all legal slots independently of the enumeration procedure.
        for u in rows.postorder():
            for v in cols.postorder():
                if v.lo <= u.cut < v.hi and u.lo <= v.cut < u.hi:
                    arr, k = slot(u, v)
                    p, q, pos = arr[k]
                    assert p is u and q is v
                    assert pos == brute(m, a, b, u.lo, u.hi, v.lo, v.hi)[1:]
                    counts["slots"] += 1
        for (x, y), (z, w) in product(intervals(len(a)), intervals(len(b))):
            got = ds.query(x, y, z, w)
            want = brute(m, a, b, x, y, z, w)
            assert got == want, (m, a, b, (x, y, z, w), got, want)
            counts["rectangles"] += 1

    # Exhaust all 2x2 Monge matrices over {-1,0,1}, starting with zero prices.
    # Visit every live/dead mask through individual assignments.
    for vals in product((-1, 0, 1), repeat=4):
        m = [vals[:2], vals[2:]]
        if not monge(m):
            continue
        a, b = [0, 0], [0, 0]
        ds = OnlineMonge(lambda i, j: m[i][j], a, b)
        check()
        for step in range(1, 16):
            bit = (step & -step).bit_length() - 1
            side, i = divmod(bit, 2)
            cur = (a, b)[side]
            cur[i] = 0 if cur[i] is None else None
            ds.assign(side, i, cur[i])
            counts["points"] += 1
            check()

    # The root switches remain unchanged although the minimum changes.
    m = [[10*(i-j)**2 for j in range(4)] for i in range(4)]
    a, b = [0]*4, list(range(4))
    ds = OnlineMonge(lambda i, j: m[i][j], a, b)
    check()
    assert ds.query(0, 3, 0, 3) == (0, 0, 0)
    assert [u.cut for u in ds.root] == [1, 1]
    ds.add(0, 0, 2)
    a[0] += 2
    counts["points"] += 1
    check()
    assert ds.query(0, 3, 0, 3) == (1, 1, 1)
    assert [u.cut for u in ds.root] == [1, 1]

    # Non-power-of-two sides, ties, huge prices, and lexicographic matrices.
    for r, c in [(1, 1), (1, 7), (6, 1), (2, 5), (5, 3), (4, 4), (6, 7), (7, 5)]:
        for mode in ("scalar", "lex"):
            m = [[rng.randrange(-4, 5) for _ in range(c)] for _ in range(r)]
            for i in range(1, r):
                for j in range(1, c):
                    m[i][j] = m[i-1][j] + m[i][j-1] - m[i-1][j-1] - rng.randrange(4)
            assert monge(m)
            if mode == "lex":
                m = [[((i//2 - j//2)**2 + 1, m[i][j]) for j in range(c)] for i in range(r)]
            a = [rng.randrange(-6, 7) for _ in range(r)]
            b = [rng.randrange(-6, 7) for _ in range(c)]
            ds = OnlineMonge(lambda i, j: m[i][j], a, b)
            check()
            for step in range(32):
                if mode == "scalar" and step % 3 == 2:
                    # Try a genuine 2D change. Directly check Monge on the new matrix.
                    for _ in range(100):
                        x, y = rng.choice(intervals(r))
                        z, w = rng.choice(intervals(c))
                        d = rng.choice([-2, -1, 1, 2])
                        new = [[m[i][j] + d*(x <= i <= y and z <= j <= w)
                                for j in range(c)] for i in range(r)]
                        if monge(new):
                            break
                    else:
                        raise AssertionError("no valid update sampled")
                    m = new
                    ds.after_rectangle_add(x, y, z, w)
                    counts["rect_adds"] += 1
                else:
                    side = rng.randrange(2)
                    cur = (a, b)[side]
                    i = rng.randrange(len(cur))
                    if cur[i] is not None and rng.randrange(3) == 0:
                        delta = rng.randrange(-10, 11)
                        cur[i] += delta
                        ds.add(side, i, delta)
                    else:
                        cur[i] = rng.choice([None, 0, rng.randrange(-20, 21), 10**40, -10**40])
                        ds.assign(side, i, cur[i])
                    counts["points"] += 1
                check()
    # Many simultaneous live slots. Move a large discount across both axes,
    # then change two non-aligned rectangle boundaries in a single operation.
    r, c = 7, 9
    m = [[100*(i-j)**2 for j in range(c)] for i in range(r)]
    a, b = [0]*r, [0]*c
    ds = OnlineMonge(lambda i, j: m[i][j], a, b)
    check()
    for side, index in [(0, 4), (1, 0), (1, 8), (0, 2), (0, 6), (1, 3)]:
        for value in [-10000, None, -100, 0]:
            (a, b)[side][index] = value
            ds.assign(side, index, value)
            counts["points"] += 1
            check()
    for x, y, z, w in [(1, 4, 3, 7), (2, 5, 1, 6), (0, 6, 1, 5), (0, 3, 0, 8)]:
        for d in [-150, 150]:
            for i in range(x, y+1):
                for j in range(z, w+1):
                    m[i][j] += d
            assert monge(m)
            ds.after_rectangle_add(x, y, z, w)
            counts["rect_adds"] += 1
            check()
    print("PASS", counts)

    # Section 6.1: compare the value-only predecessor encoding to direct search.
    n = 3
    L = n + 1
    probes = 0
    for keys in combinations(range(n*n), n):
        rows = [divmod(k, n) for k in keys]
        enc = [[-b*L*z-y+L*max(0, y-z) for z in range(n)] for b, y in rows]
        assert monge(enc)
        for x in range(n*n):
            b, z = divmod(x, n)
            v = min((enc[i][z] for i, row in enumerate(rows) if row[0] == b),
                    default=1) + b*L*z
            got = b*n-v if v <= 0 else max((k for k in keys if k < b*n), default=None)
            assert got == max((k for k in keys if k <= x), default=None)
            probes += 1
    print("PASS value-only predecessor queries:", probes)


if __name__ == "__main__":
    tests()
