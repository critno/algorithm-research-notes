"""Independent D05/H06 interface checks.  Run python -B outputs/review/check_grid_audit.py."""
from collections import Counter
from bisect import bisect_right
from random import Random
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "D"))
from check_additive import N, projected, recover, step, net, inf
rng = Random(2026122707)
stats = Counter()
p40, p200, p400 = N**40, N**200, N**400


def run_grid(n, E, b, c, d, e, A, q, with_bounds=False):
    """Test cells use D's exact primitives, but this driver sees no true values."""
    all_ids = set(range(len(E)))
    tab = {(0, j): (set(), inf, 0) for j in range(1, q+1)}
    for i in range(1, q+1):
        tab[i, 0] = (all_ids, 0, inf)
        for j in range(1, q+1):
            L, XL, YL = tab[i, j-1]
            T, XT, YT = tab[i-1, j]
            active = sorted(L-T)
            assert T <= L
            if active:
                J, beta, cost = projected(n, E, b, c, T, active)
                pred = {a for a, v in enumerate(active) if v in A}
                V, X, Y = step(n, J, beta, cost, d+2*N*XL, 4*N*(e+YT), pred)
                P = T | {active[a] for a in V}
            else:
                P, X, Y = T, 0, 0
            tab[i, j] = P, min(XT, max(X, XL)), min(YL, max(Y, YT))
    P, X, Y = tab[q, q]
    rounds = q+2 if with_bounds else (40*(q+1)+1+419)//420
    for _ in range(rounds):
        P, X, Y = recover(n, E, b, c, d, e, P, X, Y, 420)
    levels = [N**20*d, N**20*e]
    intervals = [[], []]
    for axis, v in enumerate([X, Y]):
        if v <= levels[axis]:
            continue
        i = j = q
        side = axis+1
        best = tab[i, j][side]
        while i*j:
            left, top = (i, j-1), (i-1, j)
            good, bad = (left, top) if axis == 0 else (top, left)
            z = tab[i, j][side]
            if z <= p40*tab[good][side]:
                i, j = good
            else:
                if best <= p200*z:
                    lower = p400*z
                    assert lower > v
                    assert not intervals[axis] or lower > intervals[axis][-1][1]
                    intervals[axis].append((lower, tab[bad][side]))
                i, j = bad
            best = max(best, tab[i, j][side])
        assert len(intervals[axis])*5 >= 4*q
    stats["grids"] += 1
    if with_bounds:
        return P, intervals, X, Y
    return P, intervals


def tests(k, seed):
    n = 2*k+1
    q = 4
    p = [rng.randint(-8,8) for _ in range(n)]
    # Independent flow arcs and slack loops, plus zero arcs joining different gadgets.
    E = [(2*i, 2*i+1) for i in range(k)] + [(2*k, 2*k)]*k
    E.extend((2*i, 2*k) for i in range(k))
    m = len(E)
    mags = [N**(1250*i) for i in range(k)]
    x = mags + [0]*(2*k)
    r = [0]*k + mags + [1]*k
    values = [x, r]
    sorted_all = list(map(sorted, values))
    store = [[[], []] for a in E]
    anchor = [[0, 0] for a in E]
    for turn in range(10):
        th = [0, 0] if turn<3 else [rng.choice(mags[:k//2]) for _ in range(2)]
        H = [t*N**20 for t in th]
        keep = [a for a in range(m) if turn<3 or rng.random()<.85]
        predictions = {}
        for t in keep:
            weights = [sum(w for a,w in store[t][axis] if a>H[axis]) for axis in (0,1)]
            predictions[t] = (int(weights[1]>weights[0]) if weights[0]!=weights[1]
                              else (t+seed+turn)%2)
        active = [E[t] for t in keep]
        A = {a for a,t in enumerate(keep) if not predictions[t]}
        b = net(n, active, [x[t] for t in keep])
        c = [p[E[t][0]] - p[E[t][1]] + r[t] for t in keep]
        q = 4
        last = None
        while True:
            P, cert = run_grid(n, active, b, c, *th, A, q)
            if not any(cert):
                break
            axis = int(not cert[0])
            last = (axis, cert[axis], q)
            q *= 2
            assert q < 8*m
        for a, t in enumerate(keep):
            assert values[int(a in P)][t] <= H[int(a in P)]
        if last is None:
            stats["first pass"] += 1
            continue
        axis, intervals, q = last
        stats["last fail X" if axis==0 else "last fail Y"] += 1
        for a, t in enumerate(keep):
            feedback = int(a not in P)
            mass = sum(w for table in store[t] for _,w in table)
            for h in (0, 1):
                items = store[t][h]
                for it in items:
                    if it[0] <= H[h] or not it[1]:
                        continue
                    if h != feedback:
                        it[1] = 0
                        stats["clear"] += 1
                        assert it[0] > values[h][t]
                    elif h != predictions[t]:
                        it[1] *= 2
                        stats["double"] += 1
            assert sum(w for table in store[t] for _,w in table) <= mass
            store[t][axis].extend([lo, 1] for lo, _ in intervals)
        check_stage(keep, predictions, axis, values, sorted_all, H[axis],
                    anchor, intervals, store)


def check_stage(active, pred, h, values, sorted_all, th, anchors, intervals, tables):
    # Only this independent assertion function is allowed to look up witnesses.
    truth = values[h]
    rank = lambda u: bisect_right(sorted_all[h],u)
    exceptions = 0
    prev = th
    for lo, hi in intervals:
        # The interval lower endpoints are the only observable candidate values.
        j = next(t for t in active if pred[t]!=h and lo<=truth[t]<=hi)
        v = truth[j]
        assert prev < lo <= v
        old = anchors[j][h]
        if old>th:
            assert any(a==old and w>=2 for a,w in tables[j][h])
            stats["stage hits"] += 1
        else:
            gap_old = rank(v)-rank(old)
            gap_new = rank(v)-rank(lo)
            if gap_new*2<=gap_old:
                anchors[j][h]=lo
                stats["halves"] += 1
            else:
                assert rank(v)-rank(th)>2*(rank(prev)-rank(th))
                exceptions += 1
        prev=v
    assert exceptions<=len(truth).bit_length()
    stats["exceptions"] += exceptions
    stats["intervals"] += len(intervals)


if __name__ == "__main__":
    for k in (9, 12):
        for seed in range(2):
            tests(k, seed)
    print(dict(stats))

