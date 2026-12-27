"""Finite checks for the skyline proof. Python 3.10+. No dependencies.
Run python check.py [--full]. All enumeration is intentionally slow.
"""
from collections import Counter, defaultdict
import itertools as it
import random
import sys

FULL = "--full" in sys.argv
L, H = -1, 10**8
stat = Counter()
rng = random.Random(20261227)


def le(a, b):
    return all(x <= y for x, y in zip(a, b))


def model(real, d):
    """Inclusion-exclusion, including auxiliary vertices. No graph traversal."""
    pts = dict(real)
    pts.update({-i-1: tuple(L if i == j else H for j in range(d))
                for i in range(d)})
    terms = Counter()
    for p in pts.values():
        changes = Counter({p: 1})
        for v, c in terms.items():
            if c:
                changes[tuple(map(min, v, p))] -= c
        terms.update(changes)
    who = [{p[i]: q for q, p in pts.items()} for i in range(d)]
    V = {}
    for v, c in terms.items():
        if not c or H in v:
            continue
        w = tuple(who[i][x] for i, x in enumerate(v))
        assert c == (-1)**(1 + len(set(w)))
        assert {q for q, p in pts.items() if le(v, p)} == set(w)
        V[v] = w
    return pts, V


def step(pts, v, w, i):
    a = w[i]
    if w.count(a) > 1:
        t = max(p[i] for p in pts.values()
                if all(p[j] > v[j] for j in range(len(v)) if j != i))
        assert t < v[i]
    else:
        t = min((pts[b][i] for b in w if b != a), default=H)
        assert t > v[i]
        if t == H:
            return None
    return v[:i] + (t,) + v[i+1:]


def forest(pts, V, q):
    out = defaultdict(list)
    target = {v for v, w in V.items() if q in w}
    if not target:
        return []
    for v in sorted(target):
        w = V[v]
        if v == pts[q]:
            continue
        i = next(i for i, a in enumerate(w) if a != q)
        j = next((j for j, a in enumerate(w) if j != i and a == w[i]), i)
        u = step(pts, v, w, j)
        assert u in target
        out[u].append(v)
    order = []
    def walk(v):
        order.append(v)
        for u in out[v]:
            walk(u)
            order.append(v)
    walk(pts[q])
    assert len(order) == 2*len(target)-1 and set(order) == target
    return order


def graph(pts, V, d):
    adj = {}
    cuts = Counter()
    for v, w in V.items():
        for i in range(d):
            u = step(pts, v, w, i)
            adj[v, i] = u
            if u is None:
                continue
            assert u in V and step(pts, u, V[u], i) == v
            if u[i] > v[i]:
                for t in range(0, len(pts)-d+1):
                    if v[i] <= t < u[i]:
                        cuts[i, t] += 1
    for (i, t), count in cuts.items():
        cut = {k: p[:i]+p[i+1:] for k, p in pts.items() if k >= 0 and p[i] > t}
        assert count <= len(model(cut, d-1)[1])
    stat["graph snapshots"] += 1
    stat["checked vertices"] += len(V)
    return adj


def graph_trial(real, d):
    pts, V = model(real, d)
    adj = graph(pts, V, d)
    for q in real:
        forest(pts, V, q)
    for x in real:
        R = {a: p for a, p in real.items() if a != x}
        pp, U = model(R, d)
        dead = V.keys() - U.keys()
        assert dead == {v for v, w in V.items() if x in w}
        for q in R:
            old = {v for v, w in V.items() if q in w}
            goal = {v for v, w in U.items() if q in w}
            seen = old - dead
            todo = []
            if not any(a != q and le(pp[q], p) for a, p in R.items()):
                todo.append(pp[q])
            for v in old & dead:
                for i in range(d):
                    u = adj[v, i]
                    if u in seen:
                        todo.append(step(pp, u, V[u], i))
            while todo:
                v = todo.pop()
                if v is None or v in seen:
                    continue
                assert v in U
                if q not in U[v]:
                    continue
                seen.add(v)
                for i in range(d):
                    todo.append(step(pp, v, U[v], i))
            assert seen == goal
            stat["single deletion / surviving root checks"] += 1


def scales(red, blockers, groups, m, d):
    # Find suffix mask intervals using only the tree transitions.
    total = 0
    levels = range(m.bit_length())
    for ell in it.product(levels, repeat=d):
        strides = tuple(m >> l for l in ell)
        sgn = (-1)**sum(bool(l) for l in ell)
        mass = Counter()
        for p, weight in red.items():
            idx = [a // s for a, s in zip(p, strides)]
            if all(not l or z % 2 for l, z in zip(ell, idx)):
                mass[tuple(z - bool(l) for l, z in zip(ell, idx))] += weight
        if not mass:
            continue
        radix = 1 + max(blockers, default=0)
        snap = {q: tuple((a//s)*radix + q for a, s in zip(p, strides))
                for q, p in blockers.items() if min(p) >= 0}
        pref = {}
        fsign = {}
        for group in groups:
            new = set(group) & snap.keys()
            pref.update({q: snap[q] for q in new})
            if not new:
                continue
            pts, V = model(pref, d)
            suffix = snap.keys() - pref.keys()
            buckets = defaultdict(dict)
            for q in sorted(new):
                order = forest(pts, V, q)
                if not order:
                    continue
                depth = [0]*len(order)
                for a in suffix:
                    cuts = [0]
                    for j, (v, u) in enumerate(zip(order, order[1:]), 1):
                        axis, = [i for i in range(d) if v[i] != u[i]]
                        if min(v[axis],u[axis]) < snap[a][axis] < max(v[axis],u[axis]):
                            cuts.append(j)
                    cuts.append(len(order))
                    for l, r in zip(cuts, cuts[1:]):
                        if le(order[l], snap[a]):
                            for j in range(l, r):
                                depth[j] += 1
                for v, z in zip(order, depth):
                    w = V[v]
                    if L in v or q != min(new.intersection(w)):
                        continue
                    key = tuple(a//radix for a in v)
                    buckets[key][v] = (-1)**(1+len(set(w)))
                    assert z == sum(all(snap[a][i]//radix >= key[i] for i in range(d))
                                    for a in suffix)
            for key, terms in buckets.items():
                stat["multi-vertex non-sentinel buckets"] += int(len(terms) > 1)
                v = next(iter(terms))
                if not any(le(v, snap[a]) for a in suffix):
                    total += sgn*sum(terms.values())*mass[key]
                    assert fsign.keys().isdisjoint(terms)
                    fsign.update(terms)
        if snap:
            _, U = model(snap, d)
            expected = {v: (-1)**(1+len(set(w))) for v, w in U.items() if L not in v}
            assert fsign == expected
        stat["nonempty scale checks"] += 1
    direct = sum(w for p, w in red.items() if any(le(p, a) for a in blockers.values()))
    assert total == direct, (red, blockers, groups, total, direct)
    stat["weighted union snapshots"] += 1
    return total


def blocks(seq):
    groups = []
    for q in seq:
        groups.append([q])
        while len(groups) > 1 and len(groups[-1]) == len(groups[-2]):
            b = groups.pop()
            groups[-1].extend(b)
    return groups


def skyline(points):
    return {p for p in points if not any(p != q and le(p, q) for q in points)}


def skyline_trial(d, size):
    universe = list(it.product(range(3), repeat=d))
    rng.shuffle(universe)
    base = set(universe[:size])
    ranks = [sorted(p[i] for p in base) for i in range(d)]
    def rank(p, old):
        return tuple(sum(a < x if old else a <= x for a in col) - int(not old)
                     for col, x in zip(ranks, p))
    m = 1 << (size-1).bit_length()
    wt = {p: rng.randrange(-5, 10) for p in universe}
    fresh, inserted, pool = {}, [], []
    for time in range(1, 14):
        if time in [2, 6, 9] and base:
            p = rng.choice(sorted(base))
            base.remove(p)
            pool.append(p)
        elif time in [5, 11] and fresh:
            p = fresh.pop(rng.choice(sorted(fresh)))
            pool.append(p)
        else:
            p = pool.pop() if pool and time % 3 == 0 else universe[size+time]
            assert p not in base and p not in fresh.values()
            fresh[time] = p
            inserted.append(time)
        A = set(fresh.values())
        weights = Counter()
        for p in skyline(base):
            weights[rank(p, True)] += wt[p]
        hidden = scales(weights, {q: rank(p, False) for q, p in fresh.items()},
                        blocks(inserted), m, d)
        add = sum(wt[p] for p in skyline(A) if not any(le(p, q) for q in base))
        assert sum(weights.values()) - hidden + add == sum(wt[p] for p in skyline(A | base))
        stat["weighted skyline snapshots"] += 1


def main():
    assert __debug__, "Do not disable assertions"
    for n in [1, 2, 3] + ([4] if FULL else []):
        axes = list(it.permutations(range(1, n+1)))
        for other in it.product(axes, repeat=3):
            graph_trial(dict(enumerate(zip(axes[0], *other))), 4)
            stat[f"exhaustive 4D order types n={n}"] += 1
    for d, n, trials in [(4, 7, 25), (6, 5, 10)]:
        for _ in range(trials):
            axes = [rng.sample(range(1, n+1), n) for _ in range(d)]
            graph_trial(dict(enumerate(zip(*axes))), d)
    for _ in range(18 if FULL else 5):
        red = {tuple(rng.randrange(8) for _ in range(4)): rng.randrange(-8,10)
               for _ in range(12)}
        blockers = {q: tuple(rng.randrange(8) for _ in range(4)) for q in range(1,8)}
        scales(red, blockers, blocks(blockers), 8, 4)
    for _ in range(10 if FULL else 3):
        skyline_trial(4, 8)
    skyline_trial(6, 4)
    for k in sorted(stat):
        print(k, stat[k])
    print("PASS")


if __name__ == "__main__":
    main()
