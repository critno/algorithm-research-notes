"""Exact finite checks for D/05-additive. Run python -B outputs/D/check_additive.py."""
from collections import Counter
from fractions import Fraction as F
from random import Random
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "B"))
from check_split import minflow, net
from check_repair import price, forest, scores

N, inf = 96, float("inf")
stats = Counter()


def aux(n, H, c, A):
    """All arcs of H and reversed copies in A. Unit capacities via private sinks."""
    J = H + [H[i][::-1] for i in sorted(A)]
    w = c + [-c[i] for i in sorted(A)]
    b, arcs, cost = [0]*n + [-1]*len(J), [], []
    for t, ((u, v), z) in enumerate(zip(J, w), n):
        arcs.extend([(u, t), (v, t)])
        cost.extend([z, 0])
        b[v] += 1
    f, _ = minflow(len(b), arcs, b, cost)
    assert net(len(b), arcs, f) == b
    assert not any(net(n, J, f[::2]))
    W = -sum(x*y for x, y in zip(cost, f))
    p = price(n, H, c, A, W)
    assert p is not None and W >= 0
    stats["unit calls"] += 1
    stats["positive W"] += W > 0
    return p, W


def projected(n, H, b, c, T, J):
    g, cc = forest(n, [H[i] for i in T], [c[i] for i in T])
    bb = [0]*n
    for i, v in enumerate(b):
        bb[cc[i]] += v
    arcs = [(cc[H[i][0]], cc[H[i][1]]) for i in J]
    return arcs, bb, [c[i]-g[H[i][0]]+g[H[i][1]] for i in J]


def recover(n, H, b, c, d, e, Q, X, Y, h):
    """ROOT-GRID section 1. Exact rational arithmetic."""
    den = N**(h+60)
    J = sorted(set(range(len(H)))-Q)
    A, bb, w = projected(n, H, b, c, Q, J)
    delta = 4*N*(Y+e)
    f, _ = minflow(n, A, bb)
    S = sum(max(z, 0) for z in net(n, A, f))
    assert S <= N*X+4*d and max(f+[0]) <= S
    rho = F(S, den)
    ff = [z*den//S if S else 0 for z in f]
    y, slack = minflow(n, A, net(n, A, ff), [t+delta for t in w])
    D = 2*d+N*rho
    Z = scores(n, A, [rho*z for z in y], slack, 2*N*delta)
    W = Q | {i for i, z in zip(J, Z) if z > D}
    xbound = N**2*D
    J = sorted(W)
    A, w = [H[i] for i in J], [c[i]+e for i in J]
    g, _ = forest(n, A, w)
    red = [t-g[u]+g[v] for (u, v), t in zip(A, w)]
    gamma = max([0]+[abs(t) for t in red])
    sigma = F(gamma, den)
    cost = [-((-v*den)//gamma) if gamma else 0 for v in red]
    f, _ = minflow(n, A, b)
    y, slack = minflow(n, A, net(n, A, f), cost)
    D, E = 2*(d+2*N*xbound), 2*e+sigma
    Z = scores(n, A, y, [sigma*t for t in slack], N*E)
    P = {i for i, z in zip(J, Z) if z > D}
    X1, Y1 = N**2*D, N**3*E
    assert X1 <= max(N**20*d, F(X, N**h))
    assert Y1 <= max(N**20*e, F(Y, N**h))
    stats["recover"] += 1
    return P, X1, Y1


def step(n, H, b, c, d, e, A):
    J = sorted(A)
    f0, _ = minflow(n, [H[i] for i in J], b)
    f = [0]*len(H)
    for i, t in zip(J, f0):
        f[i] = t
    D = sum(abs(v-w) for v, w in zip(b, net(n, H, f)))+d
    p, W = aux(n, H, c, A)
    E = W+e
    slack = [0 if i in A else max(0, c[i]-p[u]+p[v]) for i, (u, v) in enumerate(H)]
    Z = scores(n, H, f, slack, N*E)
    Q = {i for i, z in enumerate(Z) if z > D}
    return recover(n, H, b, c, d, e, Q, N*N*D, N**3*E, 420)


def last(z, k):
    prev = None
    for x in sorted(z, reverse=True):
        if not x or (prev is not None and x*N**200 > prev):
            continue
        prev = x
        k -= 1
        if not k:
            return x
    return 0


def separated(P, q, bound, x, A, primal):
    """Extract the chain without consulting x. Then verify every interval."""
    i = j = q
    axis = 1 if primal else 2
    peak = P[i, j][axis]
    cert = []
    while i and j:
        a = P[i, j][axis]
        assert a > bound
        left, up = (i, j-1), (i-1, j)
        free, paid = (left, up) if primal else (up, left)
        if a <= N**40 * P[free][axis]:
            i, j = free
        else:
            if N**200 * a >= peak:
                cert.append((N**400 * a, P[paid][axis], (i, j)))
            i, j = paid
        peak = max(peak, P[i, j][axis])
    assert len(cert) >= (4*q+4)//5
    prev = 0
    for lo, hi, (i, j) in cert:
        assert lo > bound and lo >= N**200 * prev and lo > prev
        U = P[i, j-1][0] - P[i-1, j][0]
        wrong = U-A if primal else U&A
        assert any(lo <= x[t] <= hi for t in wrong)
        prev = hi
        stats["witness intervals"] += 1
    stats["primal chains" if primal else "dual chains"] += 1


def grid(n, H, b, c, d, e, A, q, x, r, M=50):
    U = set(range(len(H)))
    P = {(0, j): (set(), inf, 0) for j in range(1, q+1)}
    for i in range(1, q+1):
        P[i, 0] = U, 0, inf
        for j in range(1, q+1):
            L, XL, YL = P[i, j-1]
            T, XT, YT = P[i-1, j]
            assert T <= L
            J = sorted(L-T)
            if J:
                arcs, bb, w = projected(n, H, b, c, T, J)
                d0, e0 = d+2*N*XL, 4*N*(e+YT)
                predict = {t for t, v in enumerate(J) if v in A}
                B, D, E = step(n, arcs, bb, w, d0, e0, predict)
                R = T | {J[t] for t in B}
                assert D <= max(N**20*d0, F(max([0]+[x[t] for t in J if t not in A]), N**400))
                assert E <= max(N**20*e0, F(max([0]+[r[t] for t in J if t in A]), N**400))
            else:
                R, D, E = T, 0, 0
            X, Y = min(XT, max(XL, D)), min(YL, max(YT, E))
            P[i, j] = R, X, Y
            assert all(r[t] <= Y if t in R else x[t] <= X for t in U)
            stats["cells"] += 1
    R, X, Y = P[q, q]
    final = recover(n, H, b, c, d, e, R, X, Y, 40*(q+1)+M)
    R, X, Y = final
    ax = last([x[t] for t in U-A], (q+1)//2)
    ar = last([r[t] for t in A], (q+1)//2)
    assert X <= max(N**20*d, F(ax, N**M))
    assert Y <= max(N**20*e, F(ar, N**M))
    assert all(r[t] <= Y if t in R else x[t] <= X for t in U)
    stats["grids"] += 1
    stats["both positive chain bounds"] += ax > 0 and ar > 0
    stats["dual heavy chain"] += Y > N**20*e
    stats["primal heavy chain"] += X > N**20*d
    if X > N**20*d:
        separated(P, q, N**20*d, x, A, True)
    if Y > N**20*e:
        separated(P, q, N**20*e, r, A, False)
    return X <= N**20*d and Y <= N**20*e


if __name__ == "__main__":
    rng = Random(735731)
    for it in range(170):
        n, m = rng.randint(2, 7), rng.randint(4, 12)
        arcs = [(rng.randrange(n), rng.randrange(n)) for _ in range(m)]
        vals = [0, 1, N**90, N**500, N**980, N**1650]
        x = [rng.choice(vals) if rng.getrandbits(1) else 0 for _ in arcs]
        r = [0 if v else rng.choice(vals) for v in x]
        p = [rng.randrange(-50, 51) for _ in range(n)]
        A = {i for i in range(m) if rng.getrandbits(1)}
        b, c = net(n, arcs, x), [p[u]-p[v]+z for (u, v), z in zip(arcs, r)]
        d, e = rng.choice(vals[:3]), rng.choice(vals[:3])
        b[rng.randrange(n)] -= d
        c = [v+e*rng.randrange(-1, 2) for v in c]
        stats["positive self-loops"] += any(v and u == w for (u, w), v in zip(arcs, x))
        for q in (4, 8, 16):
            if grid(n, arcs, b, c, d, e, A, q, x, r):
                break
        else:
            raise AssertionError("doubling did not terminate")
    arcs = [(2*i, 2*i+1) for i in range(6)] + [(12, 12)]*6
    x = [N**(1400*i) for i in range(6)] + [0]*6
    r = [0]*6 + [N**(1400*i) for i in range(6)]
    for q in (4, 8, 16):
        ok = grid(13, arcs, net(13, arcs, x), r, 0, 0, set(range(6, 12)), q, x, r)
    assert ok
    for n0 in (6, 8, 11):
        arcs = [(2*i, 2*i+1) for i in range(n0)] + [(2*n0, 2*n0)]*n0
        for _ in range(5):
            xx = [N**(1800*i+rng.randrange(200)) for i in range(n0)]
            rr = [N**(1800*i+rng.randrange(200)) for i in range(n0)]
            rng.shuffle(xx)
            rng.shuffle(rr)
            x, r = xx+[0]*n0, [0]*n0+rr
            grid(2*n0+1, arcs, net(2*n0+1, arcs, x), r, 1, 1,
                 set(range(n0, 2*n0)), n0-2, x, r, M=1)
    print(dict(stats))
