"""Exact finite tests for canonical prices, shifted clipping and quotients.

Run python -B check_price.py [number_of_instances].  k counts the root.
Costs, capacities and balances are integers (equivalently arbitrary common
units). All dyadic costs/prices are represented as integers times 1/prec.
"""
import random
import sys
from collections import Counter
from itertools import product

sys.dont_write_bytecode = True
import check_prefix
from check_prefix import net


def canonical(k, arcs, caps, costs, x):
    # Bellman-Ford, including all directed residual records and root arcs.
    residual = []
    for (i, j), cap, c, f in zip(arcs, caps, costs, x, strict=True):
        assert 0 <= f <= cap
        if f < cap:
            residual.append((i, j, c))
        if f > 0:
            residual.append((j, i, -c))
    d = [0] + [None]*(k-1)
    for _ in range(k-1):
        for i, j, c in residual:
            if d[i] is not None and (d[j] is None or d[j] > d[i]+c):
                d[j] = d[i]+c
    assert None not in d and d[0] == 0
    assert all(d[j] <= d[i]+c for i, j, c in residual)
    # Independent tight reachability certificate.
    seen = {0}
    for _ in range(k-1):
        seen.update(j for i, j, c in residual if i in seen and d[j] == d[i]+c)
    assert len(seen) == k
    return [-t for t in d]


def enumerate_prices(k, arcs, caps, costs, b, cnt, key):
    # Root arcs are forced zero by balance, including in the quotient.
    m = next(e for e, (i, _) in enumerate(arcs) if not i)
    assert b[0] == 0 and all(i and j for i, j in arcs[:m])
    assert all(i == 0 and j for i, j in arcs[m:])
    root = (0,)*(len(arcs)-m)
    best, opts, feasible = None, [], 0
    for vals in product(*(range(u+1) for u in caps[:m])):
        x = vals + root
        if net(k, arcs, x) != b:
            continue
        feasible += 1
        val = sum(c*f for c, f in zip(costs, x))
        if best is None or val < best:
            best, opts = val, [x]
        elif val == best:
            opts.append(x)
    assert opts
    cnt[key+"_feasible"] += feasible
    cnt[key+"_optimal"] += len(opts)
    cnt[key+"_tied"] += int(len(opts) > 1)
    p = canonical(k, arcs, caps, costs, opts[0])
    for x in opts[1:]:
        assert canonical(k, arcs, caps, costs, x) == p
    return p


def measure(k, arcs, caps, costs, b, f, q, R, true, cnt):
    assert q[0] == 0 and R > 0
    C = 4*R
    w = [c-q[i]+q[j] for (i, j), c in zip(arcs, costs)]
    clip = [min(C, max(-C, t)) for t in w]
    p, z, prec = check_prefix.scale(k, arcs, b, caps, clip, f, C, measurement=True)
    assert net(k, arcs, z) == b and C*1000*k**3 <= R*prec
    corrected = []
    for (i, j), t, u, x in zip(arcs, clip, caps, z):
        a, s = t*prec, p[i]-p[j]
        h = max(a, s) if not x else min(a, s) if x == u else s
        assert abs(h-a) <= C
        corrected.append(h)
    v = canonical(k, arcs, caps, corrected, z)
    target = [t-s for t, s in zip(true, q)]
    norm = max(map(abs, target))
    cnt["measurements"] += 1
    cnt["clipping"] += int(clip != w)
    cnt["correction"] += int(any(t*prec != h for t, h in zip(clip, corrected)))
    cnt["inside_R"] += int(norm <= R)
    if 2*max(map(abs, v)) <= 3*R*prec:
        cnt["accepted"] += 1
        cnt["accepted_clipped"] += int(clip != w)
        cnt["accepted_outside_R"] += int(norm > R)
        err = max(abs(t*prec-a) for t, a in zip(target, v))
        cnt["accepted_nonzero_error"] += int(err > 0)
        assert err <= k*C, (q, R, target, v, prec, err)
        # Restore only clipped records and check that v survives unchanged.
        full = [h if s == t else s*prec for s, t, h in zip(w, clip, corrected)]
        assert canonical(k, arcs, caps, full, z) == v
    else:
        cnt["rejected"] += 1
        assert norm > R, (q, R, target, v, prec)


def trial(rng, index, cnt):
    k = rng.randint(3, 6)
    V = list(range(1, k))
    m = rng.randint(k-1, 8)
    arcs = [tuple(rng.sample(V, 2)) for _ in range(m)]
    if index % 3 == 0:
        arcs[-1] = arcs[0]
    cnt["parallel"] += int(len(set(arcs)) < m)
    arcs += [(0, j) for j in V]
    caps = [rng.choice([1, 1, 2, 3]) for _ in range(m)] + [1]*(k-1)
    f = [rng.randint(0, u) for u in caps[:m]] + [0]*(k-1)
    b = net(k, arcs, f)
    a = rng.choice([1, 10**7, 10**22])
    costs = [rng.choice([-1, 0, 0, 1])*rng.choice([1, a]) + rng.randint(-2, 2)
             for _ in range(m)] + [0]*(k-1)
    if index % 5 == 0:
        costs[:m] = [rng.randint(-1, 1) for _ in range(m)]
    p = enumerate_prices(k, arcs, caps, costs, b, cnt, "original")
    # Centers both independent of the optimum and planted at known distances.
    R = rng.choice([2, 6, 2*10**7, 2*10**18])
    for q, r in (([0]*k, rng.choice([1, 3, a])),
                 ([0] + [rng.randint(-2*R, 2*R) for _ in V], R),
                 (p, 1),
                 ([0] + [p[i] + rng.choice([-R, R]) for i in V], R),
                 ([0] + [p[i] + rng.choice([-3*R//2, 3*R//2]) for i in V], R),
                 ([0] + [p[i] + rng.randint(-10**6, 10**6) for i in V], 10**8)):
        measure(k, arcs, caps, costs, b, f, q, r, p, cnt)
    # Merge adjacent prices or arbitrary vertices. Keep the root separate.
    if index % 2:
        rng.shuffle(V)
    else:
        V.sort(key=lambda i: p[i])
    blocks = [[0], V[:2]]
    for i in V[2:]:
        if rng.randrange(2):
            blocks.append([i])
        else:
            blocks[-1].append(i)
    group = [None]*k
    h = 0
    for j, block in enumerate(blocks):
        for i in block:
            group[i] = j
        h = max(h, max(p[i] for i in block) - min(p[i] for i in block))
    K = len(blocks)
    Q = [(group[i], group[j]) for i, j in arcs]
    B = [sum(b[i] for i in block) for block in blocks]
    assert net(K, Q, f) == B
    P = enumerate_prices(K, Q, caps, costs, B, cnt, "quotient")
    err = max(abs(P[group[i]]-p[i]) for i in range(k))
    assert err <= 2*K*h, (arcs, costs, caps, b, group, p, P, h)
    cnt["instances"] += 1
    cnt["quotient_h_zero"] += int(h == 0)
    cnt["quotient_nonzero_error"] += int(err > 0)
    cnt["quotient_error_above_h"] += int(err > h)
    cnt["representatives"] += k-1


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled.")
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 1500
    seed = 27122027
    rng, counts = random.Random(seed), Counter()
    for t in range(N):
        try:
            trial(rng, t, counts)
        except Exception:
            print("seed", seed, "trial", t)
            raise
    print("seed", seed)
    for key in sorted(counts):
        print(key, counts[key])
