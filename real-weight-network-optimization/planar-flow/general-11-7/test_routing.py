"""Small exact checks for the two routing lemmas.  Python 3.9+, no dependencies."""
from fractions import Fraction as F
from math import ceil, floor
from random import Random


def check_transfer():
    # Three nested levels on an eight-vertex line. All mixture probabilities
    # below are exact. Physical sides, not marker IDs, determine which edge was cut.
    n = 8
    lines = list(range(n))
    # A record is [source, anchor, coefficient table].
    rows = []
    for i in lines:
        rows.append((i, i - i % 2, {i: F(1)}))
    groups = []
    for r in range(0, n, 2):
        close = 2 if r < 4 else 6
        for h in (2, 6):
            p = {i: F(3 if h == close else 1, 4) for i in (r, r + 1)}
            groups.append((r, h, p))
    rows.extend(groups)
    for h in (2, 6):
        rows.append((h, 4, {i: sum(p.get(i, 0) for _, z, p in groups if z == h)
                            for i in lines}))

    count = 0
    for mask in range(1 << (n - 1)):
        cuts = {i for i in range(n - 1) if mask >> i & 1}
        touched = cuts | {i + 1 for i in cuts}
        # Unbalanced snapshots exercise the component-sum term.
        for b in ([F(5), -F(5), F(3, 13), F(1, 19), 0, -F(3, 13), 0, 2],
                  [F((i + 7)**2 * (-1)**i, 2**(31*i)) for i in lines]):
            residual = [F(0)] * n
            residual[4] = sum(b)
            flow = [F(0)] * (n + 1)
            for s, r, p in rows:
                rate = sum(b[i]*v for i, v in p.items())
                z = s
                if touched.isdisjoint(p):
                    while z != r:
                        step = 1 if r > z else -1
                        edge = min(z, z + step)
                        if edge in cuts:
                            break
                        flow[edge] += step * rate
                        z += step
                residual[z] += rate
                residual[r] -= rate
            assert all(b[i] - flow[i] + flow[i - 1] == residual[i] for i in lines)
            assert all(flow[i] == 0 for i in cuts)
            count += 1
    return count


def check_clock():
    rng = Random(123)
    grid = F(1, 2**100)
    up = lambda z: ceil(z / grid) * grid
    down = lambda z: floor(z / grid) * grid
    eta = F(1, 32)
    q = true_t = approx_t = old_a = F(0)
    c = 0
    for i in range(1, 61):
        # Large jumps may occur in either direction within a block.
        a = F(rng.randrange(1, 9), 2**(200*(i // 4)))
        d = a * F(rng.randrange(2, 100), 7)
        q0 = up(q*a/old_a) if old_a else 0
        q = q0 + up(a*eta/d)
        assert q/a >= approx_t + eta/d
        w = d * F(rng.randrange(1, 64), 64)
        hv = down(w*q0/a)
        incr = down(w*q/a) - hv
        assert abs(incr - w*eta/d) <= grid * (2 + w/a)
        for h in [grid, F(1, 8192), F(1, 128), F(1, 32)]:
            assert (incr >= h) == (w*q >= a*(hv+h))
            c += 1
        true_t += eta/d
        approx_t = q/a
        assert 0 <= a*(approx_t - true_t) <= 16*i*grid
        old_a = a
    return c


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    print("PASS", {"partial transfers": check_transfer(), "clock deadlines": check_clock()})

