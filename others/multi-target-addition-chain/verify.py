"""Finite arithmetic and scheduling checks. Python 3.10+, no packages.
These checks do not test the asymptotic existence proof or solve an SDP.
"""
from itertools import combinations, product
from random import Random


def carry_checks():
    cases = [0, 0]
    for M in (2, 4, 8, 16):
        for q in (3, 5, 11, 17, 23, 31):
            if q <= M:
                continue
            down = [M * z // q for z in range(q)]
            up = [(M * (-z % q) + q - 1) // q for z in range(q)]
            for x in range(M):
                r = (q*x+M-1)//M
                assert 0 <= r < q and down[r] == x
            for n in (2, 3):
                for data in product(range(q), repeat=n):
                    cases[n-2] += 1
                    s = sum(data)
                    a, r = divmod(s, q)
                    z = sum(down[i] for i in data)
                    c = M*s//q-z
                    t = sum(-i % q for i in data)
                    b = t//q
                    u = sum(up[i] for i in data)
                    e = u - (M*t+q-1)//q
                    assert 0 <= c < n and 0 <= e < n
                    assert z-a*M+c == down[r] and u-b*M-e == up[r]
                    if n == 2:
                        assert z+(2-a)*M+c == 2*M+down[r]
                        assert u+(2-b)*M-e == 2*M+up[r]
                        assert (2-b)*M-e > 0
                    else:
                        assert z+(3-a)*M+c == 3*M+down[r]
                        assert u+(3-b+(r == 0))*M-e == 4*M-down[r]
                        assert (3-b+(r == 0))*M-e > 0
    return cases


def demo(seed, L=7, q=257):
    # Exercise ordinary, repeated-input, and shared gates. Constants are
    # themselves built from 1. Gaps are made large even at toy scale.
    rnd = Random(seed)
    M = 1 << L
    T = 8*M
    P = 1 << 61
    R = L+66
    d = 6
    edges = [(0, 1), (2, 2), (2, 6), (6, 7), (6, 6), (7, 9),
             (3, 8), (4, 10), (5, 10), (9, 12)]
    pool = [8, 10, 11, 13, 14, 15]
    N = d+len(edges)
    mass = [1]*d
    for i, j in edges:
        mass.append(mass[i]+mass[j])
    labels = [10*R*(i+(4*N+1)*i*i) for i in range(1, N+1)]
    W = 10*(max(labels)+10*R)
    K = [10*W*a-W-b for a, b in zip(mass, labels)]
    rad = 4*len(pool)**3+1
    J = [P+i+rad*i*i+rad*rad*i**3 for i in range(1, len(pool)+1)]
    const = {1: None}
    nodes = {}
    vals = {}
    def fixed(a, b):
        assert a in const and b in const
        const.setdefault(a+b, (a, b))
        return a+b
    def multiple(n, base=T):
        assert n >= 1 and base in const
        v = base
        for bit in bin(n)[3:]:
            v = fixed(v, v)
            if bit == '1':
                v = fixed(v, base)
        return v
    def val(key):
        if isinstance(key, int):
            assert key in const
            return key
        return vals[key]
    def add(key, a, b):
        assert key not in nodes
        nodes[key] = (a, b)
        vals[key] = val(a)+val(b)
        return key

    multiple(T, 1)
    width = 3
    shifts = list(range(0, L, width))
    for shift in shifts:
        v = T
        for dig in range(1, 1 << min(width, L-shift)):
            v = fixed(v, 1 << shift)
    for a in (6*M, 6*M+1, 7*M, 7*M+1):
        multiple(a, 1)
    Z = [rnd.randrange(q) for _ in range(d)]
    X = []
    for i in range(d):
        v = fixed(multiple(K[i]-len(shifts)), M)
        for j, shift in enumerate(shifts):
            dig = ((M*Z[i]//q) >> shift) & 7
            v = add(('seed', i, j), v, T+(dig << shift))
        X.append(v)
    for h, (f,g) in enumerate(edges, d):
        s = Z[f]+Z[g]
        Z.append(s % q)
        first = add(('raw', h), X[f], X[g])
        c = M*s//q-M*Z[f]//q-M*Z[g]//q
        high = multiple(K[h]-K[f]-K[g]-1)
        for aa, cc in product(range(2), repeat=2):
            fixed(high, (7-aa)*M+cc)
        X.append(add(('pool', h), first, high+(7-s//q)*M+c))
    for i in range(N):
        assert val(X[i]) == T*K[i]+M+M*Z[i]//q
    Y = {}
    for j,i in enumerate(pool):
        Y[j,0,0] = add(('base',j), X[i], multiple(J[j]-K[i]))
        for u,v in product(range(3), repeat=2):
            if u or v:
                Y[j,u,v] = add(('ver',j,u,v), Y[j,0,0], multiple(u*M+v,1))
    expected = []
    for a,b,c in combinations(range(len(pool)), 3):
        pair = ('pair',a,b)
        if pair not in nodes:
            add(pair, Y[a,0,0], Y[b,0,0])
        zs = [Z[pool[j]] for j in (a,b,c)]
        s = sum(zs)
        v = M*s//q-sum(M*x//q for x in zs)
        tag = ('target',a,b,c)
        add(tag, pair, Y[c,2-s//q,v])
        expect = (J[a]+J[b]+J[c])*T+5*M+M*(s%q)//q
        expected.append((tag, expect))
    # Independent verifier sees just parent indices, a list of outputs
    # and the requested words. No arithmetic hints from gate values.
    keys = sorted(list(const)+list(nodes), key=val)
    idx = {t:i for i,t in enumerate(keys)}
    assert keys[0] == 1
    replay = [1]
    for i, key in enumerate(keys[1:], 1):
        ab = const[key] if isinstance(key, int) else nodes[key]
        u,v = [idx[t] for t in ab]
        assert u < i and v < i
        out = replay[u]+replay[v]
        assert replay[-1] < out < 2**R
        replay.append(out)
    assert len(replay) == len(keys)
    for key, value in expected:
        assert replay[idx[key]] == value and value.bit_length() == R
    assert replay[-1] == max(v for key, v in expected)
    return keys


if __name__ == "__main__":
    print("pair/triple cases", carry_checks())
    base = demo(0)
    for seed in range(1, 100):
        assert demo(seed) == base
    print("fixed ordered gates", len(base)-1, "assignments", 100,
          "targets each", 20)
    print("PASS")
