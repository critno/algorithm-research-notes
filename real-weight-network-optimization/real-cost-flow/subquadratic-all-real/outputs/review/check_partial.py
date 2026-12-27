"""ROOT-PARTIAL: cross-check true D05 trials, changing prices, tied threshold keys."""
from check_grid_audit import run_grid, net, N
from collections import Counter
from random import Random

stats = Counter()
rng = Random(2026122708)


def probe(table, call, D, E):
    """Neither x nor r is inspected. Small lists stand in for balanced trees."""
    events = {}
    for i,(X,Y) in enumerate(table):
        mass = sum(t for v,t in X if v>D)
        for v,t in sorted(Y,reverse=True):
            if v<=E:
                break
            mass -= t
            if mass<0:
                events[i] = v
                break
    keys = sorted(set(events.values()),reverse=True)
    full = set(range(len(table)))

    def trial(j):
        A = full if not j else full-{i for i,v in events.items() if v>=keys[j-1]}
        P, cert, u, v = call(A)
        stats["probes"] += 1
        return A, P, cert, u, v

    right = len(keys)
    A,P,bands,u,v = trial(right)
    if u<=D:
        if v<=E:
            stats["success"] += 1
            return None
        stats["end Y"] += 1
        return 1,E,A,P,bands[1]
    left = 0
    while right-left>1:
        j = (left+right)//2
        if trial(j)[3]>D:
            right = j
        else:
            left = j
    A0,P0,B0,u0,v0 = trial(left)
    A1,P1,B1,u1,v1 = trial(right)
    w = keys[left]
    assert A1<A0 and u0<=D<u1
    if v0>=w:
        stats["tie Y" if v0==w else "cross Y"] += 1
        return 1,w,A0,P0,B0[1]
    stats["cross X"] += 1
    return 0,w,A1,P0,B1[0]


def update(table, out, truth, D, E):
    """Post-hoc verifier. Only the assertions and witness lookup use truth."""
    axis, w, A, P, intervals = out
    cut = [D,w]
    assert w>=E and intervals
    wrong = A-P if axis else P-A
    largest = 0
    used = set()
    for lo,hi in intervals:
        assert lo>max(largest,cut[axis])
        j = next(j for j in wrong if lo<=truth[axis][j]<=hi)
        assert j not in used
        used.add(j)
        largest = hi
        stats["witnesses"] += 1
    for j, books in enumerate(table):
        if j in wrong:
            before = sum(t for side in books for v,t in side)
            for side in (0,1):
                for item in books[side]:
                    value,weight = item
                    if not weight or value<cut[side] or (value==cut[side] and (side==0 or axis)):
                        continue
                    if side!=axis:
                        assert value>truth[side][j]
                        stats["clear"] += 1
                        item[1] = 0
                    else:
                        item[1] *= 2
                        stats["double"] += 1
            assert sum(t for side in books for _,t in side)<=before
        books[axis].extend([lo,1] for lo,hi in intervals)


def run(k,d,e):
    q = 4
    n = 2*k+1
    graph = [(2*i,2*i+1) for i in range(k)] + [(2*k,2*k)]*k
    m = len(graph)
    x = [N**(1500*(j+1)) for j in range(k)]+[0]*k
    r = [0]*k+[N**(1500*(j+1)) for j in range(k)]
    p = [rng.randrange(-4,5) for i in range(n)]
    b = net(n,graph,x)
    c = [p[i]-p[j]+v for (i,j),v in zip(graph,r)]
    b[-1] += d
    c = [v+e*rng.randrange(-1,2) for v in c]
    D,E = N**20*d,N**20*e
    memo = {}

    def call(A):
        key = tuple(sorted(A))
        if key not in memo:
            memo[key] = run_grid(n,graph,b,c,d,e,A,q,with_bounds=True)
            stats["physical grids"] += 1
        return memo[key]
    X0 = call(set(range(m)))
    assert X0[2]<=D and X0[3]>E
    Y0 = X0[3]
    for w in (Y0,Y0*2,(Y0+E)/2):
        table = [[[[D+1,2]],[[w,2],[w,3]]] for i in range(m)]
        result = probe(table,call,D,E)
        update(table,result,(x,r),D,E)
    for _ in range(3):
        table = [[[],[]] for i in range(m)]
        for i in range(m):
            for _ in range(rng.randrange(1,6)):
                axis = rng.randrange(2)
                value = rng.choice([E,D,E+1,Y0,2*Y0,r[-1],x[2]])
                table[i][axis].append([value,rng.randrange(1,6)])
        for _ in range(25):
            result = probe(table,call,D,E)
            if result is None:
                break
            update(table,result,(x,r),D,E)
        else:
            raise AssertionError("online repetitions did not finish")
    stats["inputs"] += 1


if __name__ == "__main__":
    for k in (11,12):
        for d,e in ((0,0),(1,0),(0,1),(1,1)):
            run(k,d,e)
    print(dict(stats))
