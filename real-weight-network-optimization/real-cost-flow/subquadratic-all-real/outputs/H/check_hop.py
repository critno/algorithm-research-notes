"""Exact bounded paid-hop packing and prefix-tail tests."""
from fractions import Fraction
from random import Random


def pack(n, edges, starts, L):
    k = len(starts)
    w = (n + len(edges) + 1).bit_length()*(L+2)
    B = 2**w
    D = B**(k+2)
    h = (L+1)*(k+2)*w
    seed = [Fraction(0)]*n
    for i, s in enumerate(starts):
        seed[s] += B**i
    inc = [[] for _ in range(n)]
    for u, v, d in edges:
        assert u < v and d in (0, 1)
        inc[v].append((u,d))
    assert all(sum(d==0 for _,d in iv) <= 1 for iv in inc)
    Z = []
    actual = []
    for v, iv in enumerate(inc):
        z = seed[v] + sum(Z[u]/(D if d else 1) for u,d in iv)
        Z.append(z)
        cnt = [[0]*(L+1) for i in starts]
        for i, s in enumerate(starts):
            cnt[i][0] = int(s == v)
            for u, d in iv:
                for l in range(d,L+1):
                    cnt[i][l] += actual[u][i][l-d]
        actual.append(cnt)
        residual = z*(D**L)
        tested = [[0]*(L+1) for _ in starts]
        p = 2**(h-1)
        for l in range(L+1):
            for i in range(k+1,-1,-1):
                val = 0
                for _ in range(w):
                    choose = residual >= p
                    if choose:
                        residual -= p
                    val = 2*val+int(choose)
                    p = Fraction(p,2)
                if i<k:
                    tested[i][l] = val
                else:
                    assert val == 0
        assert 0 <= residual < 1 and tested == cnt
    return actual


def run():
    rng = Random(271228)
    slots = 0
    for _ in range(100):
        n = rng.randrange(2,13)
        starts = [rng.randrange(n) for _ in range(rng.randrange(1,6))]
        L = rng.randrange(5)
        edges = []
        for v in range(1,n):
            if rng.randrange(3):
                edges.append((rng.randrange(v),v,0))
            for _ in range(rng.randrange(6)):
                edges.append((rng.randrange(v),v,1))
        pack(n,edges,starts,L)
        slots += n*len(starts)*(L+1)
    print(f"100 multigraph DAGs, {slots} exact slots")
    n = 46
    edges = [(v-1,v,1) for v in range(1,n) for _ in range(2)] + [(0,n-1,1)]
    a = pack(n,edges,[0,n-2],1)
    assert a[-1] == [[0,1],[0,2]]
    print("long tail with 2^45 paths and parallel arcs passed")


if __name__ == "__main__":
    run()
