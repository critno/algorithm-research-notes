"""Finite checks for Appendix 07. Python 3.10+, standard library only.

The sample packings are constructed by assigning incoming copies to colors
and retaining only feasible colorings. This slow small-instance test is
independent of the star-update and tree-exchange algorithms in the proof.
"""
from collections import Counter
from itertools import product
from random import Random

rng = Random(7219)


def split(k):
    return [k//2, k//2] + ([1] if k % 2 else [])


def local():
    profiles = assignments = 0
    for k in range(2, 40):
        s = split(k)
        for a, b in product(range(k + 1), repeat=2):
            best = 1000
            for left, right in product((0, 1), repeat=2):
                for mids in product((0, 1), repeat=len(s)):
                    # C belongs to the sink, no reliance on any filler edges.
                    cost = a*left + b*right
                    for flag, size in zip(mids, s):
                        cost += size * ((2-left-right) if flag else 1)
                    best = min(best, cost)
                    assignments += 1
            assert best == min(a+b, k)
            profiles += 1
    print("local input profiles=%d assignments=%d" % (profiles, assignments))


def expand(n, edges, k):
    owner = list(range(n))
    incoming = [[] for _ in owner]
    for v in range(1, n):
        def node():
            owner.append(v)
            incoming.append([])
            return len(owner)-1

        row = [u for (u, w), c in edges.items() if w == v
               for _ in range(min(k, c))]
        assert len(row) >= k
        if len(row) == k:
            incoming[v] = row
            continue
        parts = []
        for start in range(0, len(row), k):
            x = node()
            tail = row[start:start+k]
            incoming[x] = tail + [v]*(k-len(tail))
            parts.append(x)
        while len(parts) > 1:
            a, b = parts.pop(), parts.pop()
            out = node() if parts else v
            for w in split(k):
                z = node()
                incoming[z] = [a]*w + [b]*w + [v]*(k-2*w)
                incoming[out].extend([z]*w)
            parts.append(out)
    assert len(owner) < 2 + 6*len(edges)
    assert all(len(row) == k for row in incoming[1:])
    return owner, incoming


def is_tree(parent):
    done = {0}
    for v in range(1, len(parent)):
        path = set()
        while v not in done:
            if v in path:
                return False
            path.add(v)
            v = parent[v]
        done.update(path)
    return True


def project(n, edges, k):
    owner, incoming = expand(n, edges, k)
    for attempt in range(1000):
        for row in incoming:
            rng.shuffle(row)
        trees = [[None]+[row[i] for row in incoming[1:]] for i in range(k)]
        if all(map(is_tree, trees)):
            break
    else:
        return 0, 0
    usage = Counter()
    result = []
    for t in trees:
        parent = [None]
        for v in range(1, n):
            j = v
            while owner[t[j]] == v:
                j = t[j]
            u = t[j]
            assert u < n and (u, v) in edges
            usage[u, v] += 1
            parent.append(u)
        assert is_tree(parent)
        result.append(parent)
    assert all(d <= edges[e] for e, d in usage.items())
    tight = 0
    for mask in range(2, 1 << n, 2):
        s = {v for v in range(n) if mask >> v & 1}
        val = sum(c for (u,v), c in edges.items() if u not in s and v in s)
        assert val >= k
        if val == k:
            tight += 1
            for p in result:
                assert sum(p[v] not in s for v in s) == 1
    return 1, tight


def main():
    local()
    for k in range(2, 8):
        total = tight = 0
        for _ in range(80):
            n = rng.randrange(3, 7)
            # Each input has k known arborescences and extra capacity.
            edges = Counter()
            for i in range(k):
                order = [0] + rng.sample(range(1, n), n-1)
                for j in range(1, n):
                    edges[rng.choice(order[:j]), order[j]] += 1
            u, v = rng.sample(range(1, n), 2)
            edges[u,v] += rng.randrange(1, k+1)
            a, b = project(n, edges, k)
            total += a
            tight += b
        assert total > 0 and tight > 0
        print("k=%d tested packings=%d tight cuts=%d" % (k, total, tight))
    print("All tested projections passed.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run Python without -O")
    main()

