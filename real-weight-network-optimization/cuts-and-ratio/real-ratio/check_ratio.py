"""Reproducible, exact tests for REAL-RATIO-CYCLE.md and its appendix.

Run with Python 3.10+ and no dependencies.  This is a small-graph verifier.
It enumerates cycles and cuts. It does not implement the near-linear data structure.
"""
from collections import Counter
from fractions import Fraction as F
from random import Random

rng = Random(27122026)
counts = Counter()
one = F(1)
zero = F(0)


def scalar():
    # Input values with unrelated powers and odd denominators.
    return F(rng.randint(-7, 7), rng.randint(1, 9)) * F(2) ** rng.choice(
        (-280, -113, -32, -1, 0, 1, 25, 99, 271))


def dot(w, x):
    return sum((a*b for a, b in zip(w, x, strict=True)), zero)


def norm(w, x):
    return dot(w, list(map(abs, x)))


def gradient(edges, p):
    return [p[u]-p[v] for u, v in edges]


def residual(edges, c, t, p, lam):
    return [a-d-lam*b for a, b, d in zip(c, t, gradient(edges, p), strict=True)]


def divergence(n, edges, w):
    g = [zero]*n
    for (u, v), a in zip(edges, w, strict=True):
        g[u] += a
        g[v] -= a
    return g


def cycles(n, edges):
    """Enumerate directed simple cycles by their smallest vertex, preserving arc IDs."""
    adj = [[] for _ in range(n)]
    for i, (u, v) in enumerate(edges):
        adj[u].append((v, i))

    def extend(start, u, seen, path):
        for v, e in adj[u]:
            if v == start:
                yield path+(e,)
            elif v > start and v not in seen:
                yield from extend(start, v, seen | {v}, path+(e,))

    for v in range(n):
        yield from extend(v, v, {v}, ())


def total(vector, cycle):
    return sum((vector[i] for i in cycle), zero)


def truth(n, edges, c, t):
    """Enumeration establishes the answer independently of the query implementation."""
    candidates = []
    for cycle in cycles(n, edges):
        time, cost = total(t, cycle), total(c, cycle)
        if time > 0:
            candidates.append((cost/time, cycle))
        else:
            assert time == 0 and cost >= 0
    opt = min(x for x, _ in candidates)
    winners = [cy for x, cy in candidates if x == opt]
    counts["optimal cycles enumerated"] += len(winners)
    # Distances to a common zero-length sink by repeated relaxation.
    p = [zero]*n
    for _ in range(n-1):
        for (u, v), a, b in zip(edges, c, t, strict=True):
            p[u] = min(p[u], p[v]+a-opt*b)
    r = residual(edges, c, t, p, opt)
    assert min(r) >= 0
    assert all(total(r, cy) == 0 for cy in winners)
    return opt, p, r, winners


def query(n, edges, c, t, w):
    """Appendix §3.3, with explicit traversal instead of any dynamic queries."""
    ids = sorted(range(len(edges)), key=lambda i: -w[i])
    groups = list(range(n))
    tree = [[] for _ in range(n)]
    forest = []
    for i in ids:
        u, v = edges[i]
        if groups[u] == groups[v]:
            continue
        left, right = groups[u], groups[v]
        groups = [left if k == right else k for k in groups]
        forest.append(i)
        tree[u].append((v, i, 1))
        tree[v].append((u, i, -1))
    pc, pt = [None]*n, [None]*n
    for root in range(n):
        if pc[root] is not None:
            continue
        pc[root] = pt[root] = zero
        stack = [root]
        while stack:
            u = stack.pop()
            for v, e, sign in tree[u]:
                if pc[v] is None:
                    pc[v] = pc[u]-sign*c[e]
                    pt[v] = pt[u]-sign*t[e]
                    stack.append(v)
    x = [a-b for a, b in zip(c, gradient(edges, pc))]
    y = [a-b for a, b in zip(t, gradient(edges, pt))]
    j = max(ids, key=lambda i: w[i]*abs(y[i]))
    lam = x[j]/y[j] if y[j] else zero
    p = [a-lam*b for a, b in zip(pc, pt)]
    h = residual(edges, c, t, p, lam)
    alpha, direction, J = zero, [zero]*len(edges), one
    for e in forest:
        side = {edges[e][0]}
        stack = list(side)
        while stack:
            u = stack.pop()
            for v, i, _ in tree[u]:
                if i != e and v not in side:
                    side.add(v)
                    stack.append(v)
        d = gradient(edges, [F(v in side) for v in range(n)])
        cap, gain = norm(w, d), dot(w, d)
        if abs(gain) > alpha*cap:
            alpha = abs(gain)/cap
            direction = d if gain > 0 else [-a for a in d]
            J = cap
    return p, lam, h, norm(w, h), alpha, direction, J


def verify_step(edges, t, w, winners, opt, Fstar, lam, h, gamma,
                alpha, direction, J, K, force_price=False):
    assert norm(w, h) <= gamma <= K*Fstar
    if gamma == 0:
        assert lam == opt
        counts["terminal queries"] += 1
        return
    delta = one/(32*K*K)
    eta = delta/64
    if alpha >= delta:
        assert not force_price
        inc = [eta*x/J for x in direction]
        path_mass = list(map(abs, inc))
        assert dot(w, inc) == eta*alpha
        counts["pure point steps"] += 1
    else:
        H, A = dot(w, h), dot(w, t)
        nu = (H-gamma/(2*K))/A
        assert lam+nu > opt
        assert H-(opt-lam)*A >= F(29, 33)*Fstar
        z = [x-nu*y for x, y in zip(h, t)]
        assert dot(w, z) == gamma/(2*K)
        inc = [eta*x/(4*gamma) for x in z]
        path_mass = [eta*(abs(x)+abs(nu)*y)/(4*gamma) for x, y in zip(h, t)]
        assert dot(w, path_mass) <= 5*eta/8
        counts["corrected price steps"] += 1
        counts["correction sign "+str((nu > 0)-(nu < 0))] += 1
    assert all(total(inc, cy) <= 0 for cy in winners)
    assert dot(w, inc) >= eta*delta and dot(w, path_mass) <= eta
    # Worst sign of the per-edge drift between u and w in the linear term.
    assert dot(w, inc)-delta*norm(w, inc)/8-8*eta*eta >= eta*delta/2


def one_layer(n, edges, c, t, w):
    """Check a lift on a quotient star, including original endpoints inside groups."""
    owners = [rng.randrange(1, min(n, 3)+1) for _ in range(n)]
    k = max(owners)+1
    p0, pt = [scalar() for _ in range(n)], [scalar() for _ in range(n)]
    lam0 = scalar()
    child_p = [scalar() for _ in range(k)]
    child_lam = scalar()
    exc = {i for i in range(len(edges)) if rng.randrange(4) == 0}
    ordinary = [i for i in range(len(edges)) if i not in exc]
    # Group paths go through the star center. Child coordinates refer to group values.
    r = residual(edges, c, t, p0, lam0)
    s = [x-y for x, y in zip(t, gradient(edges, pt))]
    T0 = sum((w[i]*abs(s[i]) for i in ordinary), zero)
    R0 = sum((w[i]*abs(r[i]) for i in ordinary), zero)
    loop = -child_lam*T0
    parent_p = [p0[i]+child_p[owners[i]]-child_lam*pt[i] for i in range(n)]
    lam = lam0+child_lam
    parent_h = residual(edges, c, t, parent_p, lam)
    g = divergence(n, edges, w)
    child_g = [zero]*k
    for i, j in enumerate(owners):
        child_g[j] += g[i]
    signed = dot(g, p0)+dot(child_g, child_p)-child_lam*dot(g, pt)
    assert signed == dot(g, parent_p)
    assert dot(w, parent_h) == dot(w, c)-signed-lam*dot(w, t)
    mass = zero
    for i, (u, v) in enumerate(edges):
        a, b = owners[u], owners[v]
        if i in exc:
            value = r[i]-(child_p[a]-child_p[b])-child_lam*s[i]
            mass += w[i]*abs(value)
        else:
            saved = zero if a == b else (child_p[0]-child_p[a])-(child_p[0]-child_p[b])
            value = r[i]+saved+(s[i]/T0*loop if T0 else zero)
            if a != b:
                mass += w[i]*(abs(child_p[0]-child_p[a])+abs(child_p[0]-child_p[b]))
        assert parent_h[i] == value
    assert norm(w, parent_h) <= R0+mass+abs(loop)
    counts["lift and signed inner product"] += 1


def graph_check(n, edges, c, t, balanced):
    opt, cert, rstar, winners = truth(n, edges, c, t)
    m = len(edges)
    K = 2*m
    assert divergence(n, edges, balanced) == [0]*n
    for mode in range(3):
        w = balanced.copy()
        if mode == 1:
            w = [a*(1+F(rng.choice((-1, 1)), 256*K*K)) for a in w]
        if mode == 2:
            w = [a*F(rng.randrange(1, 9), 4) for a in w]
        Fstar = dot(w, rstar)
        p, lam, h, gamma, alpha, bd, J = query(n, edges, c, t, w)
        assert dot(w, bd) == alpha*J and norm(w, bd) <= J
        assert dot(w, c)-dot(divergence(n, edges, w), p)-lam*dot(w, t) == dot(w, h)
        for mask in range(1 << n):
            cut = gradient(edges, [(mask >> i) & 1 for i in range(n)])
            assert abs(dot(w, cut)) <= K*alpha*norm(w, cut)
            counts["cut inequalities"] += 1
        verify_step(edges, t, w, winners, opt, Fstar, lam, h, gamma, alpha, bd, J, K)
        if mode == 1 and Fstar:
            # Force inaccurate fits on both sides of lambda*, and use the full
            # allowed Gamma. A successful test cannot depend on a best fit.
            proxy = [scalar() for _ in range(n)]
            V = norm(w, gradient(edges, proxy))
            scale = (K-1)*Fstar/4
            price = [x+(a*scale/V if V else zero) for x, a in zip(cert, proxy)]
            for sign in (-1, 1):
                fake = opt+sign*scale/dot(w, t)
                h = residual(edges, c, t, price, fake)
                verify_step(edges, t, w, winners, opt, Fstar, fake, h, K*Fstar,
                            alpha, bd, J, K, True)
        if mode == 0:
            one_layer(n, edges, c, t, w)
    counts["graphs"] += 1


def random_graphs():
    for i in range(100):
        n = rng.randint(1, 5)
        edges = []
        for _ in range(rng.randint(2, 4)):
            vs = rng.sample(range(n), rng.randint(1, n))
            edges.extend(zip(vs, vs[1:]+vs[:1]))
        m = len(edges)
        t = [abs(scalar()) if rng.randrange(3) else zero for _ in range(m)]
        t[0] = abs(scalar()) or one
        c = [scalar() for _ in range(m)]
        # Either positive times with arbitrary signed costs, or zero-time arcs
        # whose reduced costs have a known nonnegative certificate.
        if i % 3 == 0:
            t = [x or F(1, 2**303) for x in t]
        else:
            g = gradient(edges, [scalar() for _ in range(n)])
            lam = scalar()
            c = [x+lam*y+(abs(a) if i % 7 else zero) for x, y, a in zip(g, t, c)]
        graph_check(n, edges, c, t, [one]*m)


def special_graphs():
    # Zero-time zero-cost cycle, two equal optimum cycles at very different scales,
    # and a suboptimal cycle separated by less than 2^-500.
    a, b, tiny = F(2)**1200, F(2)**-1100, F(2)**-513
    graph_check(1, [(0, 0)]*4, [zero, -3*a, -3*b, (-3+tiny)*a],
                [zero, a, b, a], [one]*4)
    # Shared-return Newton family. Both endpoints of the common arc are shared.
    for k in range(2, 7):
        edges, t, c = [(1, 0)], [zero], [zero]
        R = F(2)**150
        for j in range(1, k+1):
            time = R**(k-j)
            edges += [(0, j+1), (j+1, 1)]
            t += [time, zero]
            c += [time/2**j, zero]
        graph_check(k+2, edges, c, t, [F(k)]+[one]*(2*k))
        cs = list(cycles(k+2, edges))
        for j in range(1, k):
            lam = one/2**j
            best = min(cs, key=lambda cy: (total(c, cy)-lam*total(t, cy))/len(cy))
            assert total(c, best)/total(t, best) == lam/2
            counts["Newton transitions"] += 1


def coarse_scales():
    for _ in range(300):
        q = rng.randint(1, 6)
        n = 4*q+3
        v = [scalar() for _ in range(n)]
        if rng.randrange(3) == 0:
            v[2*q:] = [zero]*(n-2*q)
        ref = scalar()
        u = [ref*b+scalar() for b in v]
        for j in rng.sample(range(n), q):
            u[j] += F(2)**700
        chosen = sorted((j for j, x in enumerate(v) if x),
                        key=lambda j: -abs(v[j]))[:2*q+1]
        baseline = (sorted(u[j]/v[j] for j in chosen)[q]
                    if len(chosen) == 2*q+1 else zero)
        rest = [j for j in range(n) if j not in chosen]
        theta = sorted((abs(u[j]-baseline*v[j]) for j in rest), reverse=True)[q]
        for mu in (ref, baseline, scalar(), zero):
            quantile = sorted((abs(a-mu*b) for a, b in zip(u, v)), reverse=True)[q]
            assert theta <= 2*quantile
            counts["coarse scale inequalities"] += 1


def two_loop_filter(T, U):
    """Run until actual deletion at M^4. Represent w and s as integers in units 1/D.

    Loop 0: time T, ratio 0.  Loop 1: time U, ratio kappa = 2^-500.
    A weighted median gives K=1. The common positive kappa cancels analytically.
    All three source contributions are truncated separately toward zero as in §5.
    A scan after each step replaces the lazy reporter. We reset an edge once its
    accumulated weighted absolute mass reaches eta/2.
    """
    M = 1 << 16
    D = M**30
    eta_den = 2048
    threshold = D*M**4
    s, w, mass = [D, D], [D, D], [0, 0]
    steps = reports = 0
    coef = D*D//(8*eta_den)
    stop_mass = D*D//(2*eta_den)
    while True:
        a = w[0]*T+w[1]*U
        # The two chosen separations keep the active weighted median fixed.
        if T > U:
            assert w[0]*T >= w[1]*U
            # lambda=0, H=Gamma, nu=Gamma/(2A).
            raw = 2*coef//w[1]
            x, y = coef*T//a, coef*U//a
            ds0, ds1, m0, m1 = -x, raw-y, x, raw+y
        else:
            assert w[0]*T < w[1]*U
            # lambda=kappa, H=-Gamma, nu=-3Gamma/(2A).
            raw = 2*coef//w[0]
            x, y = 3*coef*T//a, 3*coef*U//a
            ds0, ds1, m0, m1 = x-raw, y, x+raw, y
        assert ds0 <= 0 < ds1
        assert w[0]*m0+w[1]*m1 <= 2*stop_mass
        assert w[0]*ds0+w[1]*ds1 >= D*D//(eta_den*32)
        steps += 1
        assert steps < 2_000_000
        s[0] += ds0
        s[1] += ds1
        mass[0] += m0
        mass[1] += m1
        for i in range(2):
            if w[i]*mass[i] >= stop_mass:
                reports += 1
                if s[i] > threshold:
                    assert i == 1 and s[0] <= D and reports <= 2*steps
                    # Only the zero-ratio loop remains. Its residual is zero.
                    counts["two-loop full runs"] += 1
                    counts["two-loop iterations"] += steps
                    counts["two-loop reports"] += reports
                    return
                mass[i] = 0
                w[i] = D*D//max(D//4, s[i])
            assert abs(w[i]*max(D//4, s[i])-D*D) <= 2*stop_mass


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O. Assertions are the checks.")
    special_graphs()
    random_graphs()
    coarse_scales()
    two_loop_filter(2**201, 1)
    two_loop_filter(1, 2**201)
    assert counts["correction sign 1"] and counts["correction sign -1"]
    assert counts["pure point steps"] and counts["terminal queries"]
    print("PASS | exact rational arithmetic | seed 27122026")
    for name, count in sorted(counts.items()):
        print(f"{name}: {count}")

