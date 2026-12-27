"""Finite checks of the prefix-chain periodic AP comparison.

No dependencies. Data symbols are bytes 1..254. A finite threshold ends in
byte 0 or 255, denoting an endmarker below or above every data symbol.
The reference expands the exact periodic key separately for each overlap.
The tested formula counts a whole AP by arithmetic and at most two comparisons.
Run with python verify_periodic.py (assertions enabled).
"""
from collections import Counter
from random import Random

RNG = Random(20261227)
stats = Counter()


def repeated(z, n):
    return (z * ((n + len(z) - 1) // len(z)))[:n]


def sample(n, low=1, high=4):
    return bytes(RNG.randint(low, high) for _ in range(n))


def is_lyndon(s):
    return all(s < s[j:] for j in range(1, len(s)))


def left_children(x):
    """Build the actual tree by using the longest Lyndon proper prefix."""
    todo = [(0, len(x))]
    nodes = set()
    while todo:
        l, r = todo.pop()
        if r-l > 1:
            k = r-1
            while not is_lyndon(x[l:k]):
                k -= 1
            nodes.add((l, k))
            todo.extend(((l, k), (k, r)))
    return nodes


def mismatch(a, z):
    for i, char in enumerate(a):
        if char != z[i % len(z)]:
            return i, char < z[i % len(z)]
    return None, None


def formula(x, l, r, c, z, count, w):
    """Count j in [0,count) with x[c:r] f^infty < z^j W."""
    f, lead, q = x[l:r], x[c:r], len(z)
    u = r-c
    def clip(k):
        return min(count, max(0, k))
    d, w_smaller = mismatch(w, z)
    assert d is not None  # the endmarker always differs
    a, y_smaller = mismatch(lead, z)
    if a is not None:
        # d+j*q < a gives the sign from W. For d+j*q > a use Y.
        before = clip((a-d+q-1)//q)
        after = clip((a-d)//q+1)
        total = (not w_smaller)*before + y_smaller*(count-after)
        stats["early_break"] += 1
        if after > before:
            assert after == before+1 and a == d+before*q
            wt = (z*before + w)[a:]
            yt = lead[a:] + repeated(f, len(wt))
            total += yt[:len(wt)] < wt
            stats["aligned_break"] += 1
        return total

    m, v = divmod(u, q)
    # Validate the sign and the stated bound separately from the count.
    v_word = z[:v] + repeated(f, 2*q)
    delta, less = mismatch(v_word, z)
    assert less and delta < 2*q
    stats["periodic"] += 1
    stats["delta_ge_q"] += delta >= q
    stats["nonzero_residue"] += v != 0
    if not w_smaller:
        stats["upper_W"] += 1
        return count

    e = d//q
    D = w[e*q:]
    assert mismatch(D, z)[0] < q
    total = count-clip(m+2-e)
    stats["direct_true_terms"] += total
    stats["direct_false_terms"] += clip(m-e)
    for k in (0, 1):
        j = m+k-e
        if 0 <= j < count:
            rhs = z*k + D
            lhs = z[:v] + repeated(f, len(rhs))
            total += lhs[:len(rhs)] < rhs
            stats["exception_m_plus_" + str(k)] += 1
    return total


def check_family(kind, x, nodes, chain, B, J, q, count):
    c = chain[0][1]
    z = x[c-q:c]
    assert count >= 2 and J-(count-1)*q >= 4*B
    assert J <= c-chain[0][0]
    assert all(node in nodes for node in chain)
    assert all(l2 <= l1 and r1 < r2 for (l1,r1),(l2,r2) in zip(chain, chain[1:]))
    stats[kind + "_families"] += 1
    stats["nonconstant_left_families"] += chain[0][0] != chain[-1][0]
    for l, r in chain:
        assert 0 <= r-c <= B and c-q >= l and q < r-l
        assert is_lyndon(x[l:r])
        lead, f = x[c:r], x[l:r]
        # Include thresholds that agree with the key right up to the marker,
        # as well as thresholds with a random or periodic continuation.
        a, _ = mismatch(lead, z)
        m = (r-c)//q
        tails = [sample(RNG.randint(1, 15)),
                 repeated(z, RNG.randint(1, 4*q)),
                 z*(m+1) + bytes([max(1,z[0]-1)]),
                 lead + f[:RNG.randint(1, len(f))],
                 lead + f + f[:1]]
        if a is not None:
            tails.append(repeated(z, a) + lead[a:a+1] + sample(3))
        for tail in tails:
            Q = x[c-J:c] + tail
            for marker in (0, 255):
                w = Q[J:] + bytes([marker])
                got = formula(x, l, r, c, z, count, w)
                expected = 0
                for j in range(count):
                    h = J-j*q
                    assert 4*B <= h < len(Q)
                    assert x[c-h:c] == Q[:h]
                    rhs = Q[h:] + bytes([marker])
                    assert rhs == z*j + w
                    # Direct oracle. Do not use the AP or the mismatch split.
                    lhs = (x[c:r] + f*(1 + len(rhs)//len(f)))[:len(rhs)]
                    expected += lhs < rhs
                assert got == expected, (x, chain, l, r, B, Q, q, count,
                                         marker, got, expected)
                stats["AP_counts"] += 1
                stats["individual_comparisons"] += count


def artificial():
    for b in range(1, 10):
        for q in (1, 2, 3, 4, 6, 9):
            for mode in range(4):
                z = sample(q, 3, 5)
                n = (4*b+q-1)//q+RNG.randint(1, 4)
                base = bytes([1]) + z*n
                # With two copies, the shortest prefix factor starts at the
                # second copy. The next symbol induces a merge to start 0.
                x = (base + bytes([2]) if mode >= 2 else b"") + base
                c, l0 = len(x), len(x)-len(base)
                extension = repeated(z, b+1)
                if mode % 2:
                    cut = RNG.randrange(b)
                    extension = extension[:cut]+bytes([6])+extension[cut+1:]
                x += extension
                assert is_lyndon(x)
                nodes = left_children(x)
                chain = [(l0,c)] + [(0,c+j) for j in range(1, b+1)]
                check_family("artificial", x, nodes, chain, b, q*n, q,
                             1+(q*n-4*b)//q)


def random_cases():
    for _ in range(1100):
        n = RNG.randint(18, 66)
        s = sample(n, 1, RNG.choice((2,2,3,4)))
        x = min(s[j:]+s[:j] for j in range(n))
        if not is_lyndon(x):
            continue
        nodes = left_children(x)
        stats["random_Lyndon_inputs"] += 1
        candidates = []
        for l0, c in sorted(nodes):
            if c-l0 < 5:
                continue
            for B in (1, 2, 3):
                if c+B >= n:
                    continue
                last = [(l,r) for l,r in nodes if r == c+B and l <= l0]
                if not last:
                    continue
                l, r = min(last)
                for q in range(1, c-l0-4*B+1):
                    if x[c-4*B:c] != x[c-4*B-q:c-q]:
                        continue
                    J = 4*B+q
                    while J < c-l0 and x[c-J-1] == x[c-J-1+q]:
                        J += 1
                    candidates.append(([(l0,c),(l,r)], B, J, q,
                                       1+(J-4*B)//q))
        stats["random_inputs_with_AP"] += bool(candidates)
        for args in RNG.sample(candidates, min(5, len(candidates))):
            check_family("random", x, nodes, *args)


if __name__ == "__main__":
    assert __debug__
    artificial()
    random_cases()
    print("PASS", dict(sorted(stats.items())))
