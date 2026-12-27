"""Finite tests for the unknown-threshold pivot search (Python >= 3.10, stdlib).

Run with python check_pivot.py [--seed 20261227] [--random 40].
All capacities, thresholds and comparison operands are integers after clearing
common denominators. The only floating point sentinel is positive infinity.

Part 1 enumerates all oriented cuts of small graphs, including nonterminal
vertices, and tests every pivot in C*. Part 2 simulates only the selection
logic on much larger path bottleneck metrics. It uses a covering family of
actual path cuts, a strict-threshold decision oracle, and offline answers to
the final order-statistic queries. It does not implement the approximate GH,
embedding, isolating-cut, hit-and-miss, SSMC, or maxflow algorithms. Runtime
here makes no claim about the runtime of any of those algorithms.
"""

import argparse
from collections import Counter, deque
from itertools import combinations, product
from math import inf
from random import Random


def quota(k):
    return (3*k + 3)//4


def members(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask -= bit


def enumerate_graph(n, edges):
    """Compute ALL ordered source-side minimal mincuts by brute force."""
    full = (1 << n) - 1
    weights = [0] * (1 << n)
    for s in range(1, full):
        weights[s] = sum(c for i, j, c in edges if ((s >> i) ^ (s >> j)) & 1)
    lam = [[inf]*n for _ in range(n)]
    side = [[0]*n for _ in range(n)]
    # For each ordered pair the first separator of least cost and cardinality
    # is the intersection of all minimum source sides. Check the intersection
    # independently on the smaller instances.
    pending = [full ^ (1 << i) for i in range(n)]
    unresolved = full
    for s in sorted(range(1, full), key=lambda x: (weights[x], x.bit_count())):
        for i in members(s & unresolved):
            for j in members(pending[i] & ~s):
                lam[i][j] = weights[s]
                side[i][j] = s
            pending[i] &= s
            if not pending[i]:
                unresolved ^= 1 << i
        if not unresolved:
            break
    assert not unresolved
    for i, j in combinations(range(n), 2):
        assert lam[i][j] == lam[j][i]
        if n <= 9:
            src, dst = full, full
            for s in range(1, full):
                if s >> i & 1 and not s >> j & 1 and weights[s] == lam[i][j]:
                    src &= s
                    dst &= full ^ s
            assert src == side[i][j] and dst == side[j][i]
    return lam, side


def approx_tree(U, lam, rng):
    """Maximum spanning tree of the exact metric, each weight reduced by <=1%.

    Both matrices are measured in hundredths. Verify the approximation on
    every pair, so this test does not assume any particular tree generator.
    """
    pairs = list(combinations(U, 2))
    rng.shuffle(pairs)
    pairs.sort(key=lambda ij: -lam[ij[0]][ij[1]])
    group = {i:i for i in U}
    tree = {i:[] for i in U}
    for i, j in pairs:
        a, b = group[i], group[j]
        if a == b:
            continue
        group = {t:(a if g == b else g) for t, g in group.items()}
        w = rng.choice((99, 100))*lam[i][j]
        tree[i].append((j, w))
        tree[j].append((i, w))
    L = {}
    for i in U:
        row = {i:inf}
        stack = [i]
        while stack:
            x = stack.pop()
            for y, w in tree[x]:
                if y not in row:
                    row[y] = min(row[x], w)
                    stack.append(y)
        assert all(99*lam[i][y] <= row[y] <= 100*lam[i][y] for y in U if y != i)
        L[i] = row
    return L


def check_small(U, lam, side, rng, stats):
    k = len(U)
    b = quota(k)
    mask = sum(1 << i for i in U)
    # Determine true threshold independently by scanning exact cut values.
    for x in sorted({lam[i][j] for i, j in combinations(U, 2)}, reverse=True):
        classes = {frozenset(j for j in U if lam[i][j] >= x) for i in U}
        large = [cls for cls in classes if len(cls) >= b]
        if large:
            break
    assert len(large) == 1
    C, tau = large[0], x
    assert all(sum(lam[i][j] > tau for j in U) < b for i in U)
    L = approx_tree(U, lam, rng)
    score0 = {i:sorted(L[i].values(), reverse=True)[b-1] for i in U}
    witness = max(U, key=score0.get)
    tau0 = score0[witness]
    D = {i for i in U if 100*L[witness][i] >= 99*tau0}
    assert 99*tau <= tau0 <= 100*tau
    assert C <= D
    assert all(100*L[i][j] >= 99*tau0 for i in D for j in D)
    scores = {i:sorted((lam[i][j] for j in U), reverse=True)[b-1] for i in D}
    assert max(scores.values()) == tau
    assert {i for i in D if scores[i] == tau} == C
    stats["terminal_sets"] += 1
    stats["D_larger_than_C"] += (D != C)
    stats["D_smaller_than_U"] += (len(D) < k)
    stats["zero_threshold"] += (tau == 0)
    for r in C:
        eligible = sum(16*(side[t][r] & mask).bit_count() <= 15*k
                       for t in U if t != r)
        assert 16*eligible >= k, (U, r, C, eligible)
        stats["balanced_pivots"] += 1
        stats["pivots_with_ineligible_targets"] += (eligible < k-1)


def small_tests(rng, count):
    stats = Counter()
    # Every labelled 4-vertex simple graph on alphabet {0,99,100}, including
    # disconnected examples. All 11 terminal subsets with size >= 2.
    pairs = list(combinations(range(4), 2))
    for capacities in product((0, 99, 100), repeat=len(pairs)):
        lam, side = enumerate_graph(4, [(i,j,w) for (i,j),w in zip(pairs, capacities)])
        for mask in range(1, 16):
            if mask.bit_count() >= 2:
                check_small(list(members(mask)), lam, side, rng, stats)
        stats["enumerated_graphs"] += 1
    for _ in range(count):
        n = rng.randrange(5, 10)
        alphabet = [0, 0, 0, 1, 2, 99, 100, 101, 1 << 200, (1 << 200)+1]
        edges = [(i,j,rng.choice(alphabet)) for i,j in combinations(range(n), 2)]
        lam, side = enumerate_graph(n, edges)
        for k in range(2, n+1):
            check_small(rng.sample(range(n), k), lam, side, rng, stats)
        stats["sampled_graphs"] += 1
    # k<=16 makes the individual eligibility bound automatic. Here weak
    # leaves tied at the threshold have ineligible targets in the strong core.
    # In the second graph one leaf is strictly weaker than the threshold.
    for low in (100, 99):
        edges = [(0, i, low if i == 1 else (100 if i <= 6 else 300))
                 for i in range(1, 17)]
        lam, side = enumerate_graph(17, edges)
        check_small(list(range(17)), lam, side, rng, stats)
        stats["targeted_17_graphs"] += 1
    assert stats["pivots_with_ineligible_targets"] > 0
    return stats


def path_scores(w, b):
    """Bottleneck path on vertices 0,...,len(w). Self counts as +infinity.

    The b-th largest entry of row i is the best bottleneck of a window of
    b vertices containing i. Two sliding deque passes evaluate all scores.
    """
    minima = []
    q = deque()
    for i, e in enumerate(w):
        while q and q[0] <= i-(b-1):
            q.popleft()
        while q and w[q[-1]] >= e:
            q.pop()
        q.append(i)
        if i >= b-2:
            minima.append(w[q[0]])
    q.clear()
    scores = []
    for i in range(len(w)+1):
        while q and q[0] <= i-b:
            q.popleft()
        if i < len(minima):
            while q and minima[q[-1]] <= minima[i]:
                q.pop()
            q.append(i)
        scores.append(minima[q[0]])
    return scores


def has_large(w, b, p, strict):
    """Oracle for existence of a b-vertex component, using >p or >=p."""
    run = 1
    for e in w:
        if (e > p if strict else e >= p):
            run += 1
            if run >= b:
                return True
        else:
            run = 1
    return False


def prices(w, A, b, limit, upper):
    """One price per active vertex, using only known information.

    Keep prefixes and suffixes with <= limit active vertices and < b ORIGINAL
    terminals. On paths these include every required small minimal outside
    cut. Add singleton cuts as distractors. Optionally skip any price above a
    certified upper bound on tau*. Aggregate distinct ties per vertex.
    """
    k, a = len(w)+1, len(A)
    left, right = [inf]*a, [inf]*a
    j = 0
    for i, c in enumerate(w):
        if j < a and A[j] == i:
            j += 1
        if c > upper:
            continue
        if i+1 < b and 0 < j <= limit:
            left[j-1] = min(left[j-1], c)
        if k-i-1 < b and 0 < a-j <= limit:
            right[j] = min(right[j], c)
    for i in range(a-2, -1, -1):
        left[i] = min(left[i], left[i+1])
    for i in range(1, a):
        right[i] = min(right[i], right[i-1])
    costs = []
    for j, t in enumerate(A):
        single = (w[t-1] if t else 0) + (w[t] if t < k-1 else 0)
        costs.append(min(left[j], right[j], single if single <= upper else inf))
    return costs


def check_path(w, rng, stats, prune=False):
    k = len(w)+1
    b = quota(k)
    h = (2*k-1).bit_length()
    limit = 200*h  # 1/epsilon, Q=1 for required outside cuts on a path
    approx = [e*rng.randint(990, 1000) for e in w]  # thousandths
    Lscores = path_scores(approx, b)
    tau0 = max(Lscores)
    v = Lscores.index(tau0)
    first = last = v
    while first > 0 and 100*approx[first-1] >= 99*tau0:
        first -= 1
    while last+1 < k and 100*approx[last] >= 99*tau0:
        last += 1
    A = list(range(first, last+1))
    # Reference only. Neither candidate prices nor the decision oracle reads
    # this threshold, these scores, or C.
    scores = path_scores(w, b)
    tau = max(scores)
    C = {i for i, s in enumerate(scores) if s == tau}
    assert 990*tau <= tau0 <= 1000*tau and C <= set(A)
    lo, hi = min(C), max(C)
    assert len(C) == hi-lo+1 >= b
    stats["paths"] += 1
    stats["D_strict"] += (len(C) < len(A) < k)
    halves = 0
    while len(A) > limit:
        a = len(A)
        before = sum(i in C for i in A)
        cost = prices(w, A, b, limit, tau0//990 if prune else inf)
        p = sorted(cost)[(a-1)//limit]  # ceil(epsilon*a)-th, one-based
        delete = has_large(w, b, p, strict=True)
        assert delete == (p < tau)
        assert has_large(w, b, p, strict=False) == (p <= tau)
        stats["p_infinite" if p == inf else "p_below" if delete else
              "p_equal" if p == tau else "p_above"] += 1
        cheap = {i for i, c in zip(A, cost) if c < tau}
        assert not cheap & C
        for outside in ([i for i in A if i < lo], [i for i in A if i > hi]):
            if len(outside) <= limit:
                assert set(outside) <= cheap
        if delete:
            A = [i for i, c in zip(A, cost) if c > p]
            assert (a-len(A))*limit >= a and before == sum(i in C for i in A)
        else:
            assert len(cheap)*limit < a
            stats["halves_with_cheap"] += bool(cheap)
            stats["halves_with_uncovered_outside"] += (a-before > len(cheap))
            A = A[1::2]  # even positions under one-based indexing
            halves += 1
        after = sum(i in C for i in A)
        assert halves <= h and after*100*h >= len(A)*(75*h-2*halves)
        assert len(A) < a
    # Simulate querying only the surviving source scores. Check the chosen
    # pivot once more by constructing its exact SSMC row directly.
    r = max(A, key=scores.__getitem__)
    row = [inf]*k
    for i in range(r-1, -1, -1):
        row[i] = min(row[i+1], w[i])
    for i in range(r+1, k):
        row[i] = min(row[i-1], w[i-1])
    assert sorted(row, reverse=True)[b-1] == tau and r in C
    assert {i for i,x in enumerate(row) if x >= tau} == C
    stats["survivors_total"] += len(A)


def path_tests(rng):
    stats = Counter()
    k, t = 32771, 10**15+7
    for i in range(6):
        w = [t]*(k-1)
        if i == 1:
            w[0] -= 1  # p=t but a genuinely cheaper point exists
        elif i == 2:
            w = [2*t]*(k-1)
            w[k//2] = t
        elif i == 3:
            w[6900] -= 1  # large, initially uncovered outside component
        elif i == 4:
            for j in range(0, 3900):
                w[j] -= 1 + (3900-j)//500
            w[k-3200] -= 1
            w[499] = 1  # some original terminals outside D
        elif i == 5:
            for j in range(0, 4000):
                w[j] -= rng.randint(1, 15)
                w[-1-j] -= rng.randint(1, 15)
        check_path(w, rng, stats)
        if i == 2:
            check_path(w, rng, stats, prune=True)
    for key in ("p_infinite", "p_below", "p_equal", "p_above",
                "halves_with_cheap", "halves_with_uncovered_outside", "D_strict"):
        assert stats[key], key
    return stats


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seed", type=int, default=20261227)
    parser.add_argument("--random", type=int, default=40)
    args = parser.parse_args()
    if not __debug__:
        parser.error("This script requires assertions. Run without -O.")
    if args.random < 0:
        parser.error("--random must be nonnegative")
    print("seed", args.seed, "random", args.random)
    rng = Random(args.seed)
    print("small", dict(sorted(small_tests(rng, args.random).items())))
    print("path", dict(sorted(path_tests(rng).items())))
    print("PASS: finite pivot checks only")


if __name__ == "__main__":
    main()
