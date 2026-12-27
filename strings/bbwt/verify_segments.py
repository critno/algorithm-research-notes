"""Small-instance reconstruction for BBWT-FOUR-THIRDS.md (Python 3.10+).

This is deliberately slow. It expands the auxiliary texts, uses direct scans
for the rank predicates and evaluates the contribution rules cut by cut.
The external reference factors each original rotation with Duval and compares
periods by AB vs BA. Run with assertions enabled. No third-party packages.
"""
from collections import Counter, defaultdict
from functools import cmp_to_key
from itertools import product, groupby
from random import Random

stats = Counter()


def repeat(w, h):
    return (w * ((h + len(w) - 1) // len(w)))[:h]


def duval(s):
    i = 0
    while i < len(s):
        j, k = i + 1, i
        while j < len(s) and s[k] <= s[j]:
            k = i if s[k] < s[j] else k + 1
            j += 1
        while i <= k:
            yield s[i:i+j-k]
            i += j-k


def reference(w):
    def compare(u, v):
        return (u+v > v+u) - (u+v < v+u)
    rows = [u[j:]+u[:j] for u in duval(w) for j in range(len(u))]
    rows.sort(key=cmp_to_key(compare))
    return 1 + sum(u[-1] != v[-1] for u, v in zip(rows, rows[1:]))


def lyndon(s):
    return all(s < s[i:] for i in range(1, len(s)))


def tree(x, side):
    # Nodes are (side,l,r), values are (heavy,path label,first cut,last cut).
    ans = {}

    def rec(l, r, path):
        if r-l == 1:
            return
        if side == "P":
            k = next(i for i in range(r-1, l, -1) if lyndon(x[l:i]))
        else:
            k = next(i for i in range(l+1, r) if lyndon(x[i:r]))
        for a, b in [(l, k), (k, r)]:
            heavy = (a == l) == (k-l >= r-k)
            label = path if heavy else (a, b)
            if (side == "P") == (a == l):
                first, last = (k, r-1) if side == "P" else (l+1, k)
                ans[(side, a, b)] = (heavy, label, first, last)
            rec(a, b, label)
    rec(0, len(x), (0, len(x)))
    return ans


def segments(x, B, nodes):
    d = len(x)
    for a in range(1, d, B):
        b = min(d-1, a+B-1)
        def layout(t):
            fixed, moving = [], {}
            for node, (heavy, path, first, last) in nodes.items():
                side, l, r = node
                if not first <= t <= last:
                    continue
                if not heavy:
                    if first <= a and last >= b:
                        fixed.append(node)
                elif (r <= a if side == "P" else l >= b):
                    fixed.append(node)
                elif (l < a-4*B if side == "P" else r > b+4*B):
                    assert side not in moving
                    moving[side] = (path, node)
            return ((tuple(fixed), tuple(sorted((s,p) for s,(p,_) in moving.items()))),
                    t, {s: v[1] for s,v in moving.items()})
        for (fixed, _), g in groupby(map(layout, range(a,b+1)), key=lambda e: e[0]):
            moves = {t: m for _,t,m in g}
            cores = {}
            for side in next(iter(moves.values())):
                fs = [m[side] for m in moves.values()]
                L = max(l for _,l,r in fs)
                c = min(r for _,l,r in fs)
                cores[side] = (L, c)
                tails = [x[c:r]+repeat(x[l:r], 4*d) for _,l,r in fs]
                assert [y[:3*d] for y in tails] == sorted(y[:3*d] for y in tails)
                stats["varying_cores"] += (len(set(fs)) > 1 and c-4*B > L)
            yield fixed, moves, cores


def actual(x, nodes, power, seg, B, t, H):
    d = len(x)
    fixed, moves, cores = seg
    parts = [v for v, (_,_,a,b) in nodes.items() if a <= t <= b]
    if power:
        parts.append(("X",0,d))
    parts.sort(key=lambda v: ("SXP".index(v[0]), v[1]))
    assert [x[l:r] for _,l,r in parts] == list(duval(x[t:]+x*power+x[:t]))
    rows = []
    for node in parts:
        s,l,r = node
        f = x[l:r]
        for p in range(l,r):
            keep = node in fixed or s == "X"
            if moves[t].get(s) == node:
                L,c = cores[s]
                keep = L < p <= c-4*B
            rows.append((repeat(x[p:r]+x[l:p], H), f[p-l-1], keep, node, p))
    return sorted(rows)


def check_bwt_extraction(T, K, minority):
    """Use a literal SA to test LF bisection and detection of mixed groups."""
    sa = sorted(range(len(T)), key=lambda p: T[p:])
    isa = {p:i for i,p in enumerate(sa)}
    bwt = [T[p-1] for p in sa]
    lf = [isa[(p-1) % len(T)] for p in sa]
    out = []
    def bisect(i,j):
        if bwt[i] == bwt[j] and lf[j]-lf[i] == j-i:
            out.extend([bwt[i]] * (j-i+1))
            return
        m = (i+j)//2
        bisect(i,m)
        bisect(m+1,j)
    bisect(0,len(T)-1)
    assert bwt == out
    mixed = set()
    for i in range(1,len(T)):
        if out[i-1] != out[i]:
            p,q = sa[i-1],sa[i]
            if T[p:p+K] == T[q:q+K]:
                mixed.add(T[p:p+K])
    groups = defaultdict(list)
    for p in sa:
        C = T[p:p+K]
        if C in mixed:
            groups[C].append(p)
    recovered = set()
    for positions in groups.values():
        freq = Counter(T[p-1] for p in positions)
        default = min(freq, key=lambda c: (-freq[c],c))
        recovered.update(p for p in positions if T[p-1] != default)
    assert minority == recovered
    stats["lf_texts"] += 1


def auxiliary(x, nodes, segs, power, K):
    # Explicit expansion of Section 5. Also remember the exact slot offsets.
    S, d = len(segs), len(x)
    chunks = [x]
    length, offset = d, {}
    def add(label, f, count, phase=0):
        nonlocal length
        w = f[phase:] + f[:phase]
        piece = w[-1] + repeat(w, count + 2*K)
        offset[label] = (length+1, phase)
        chunks.append(piece)
        length += len(piece)
    add("internal", x, S*d)
    if power:
        add(("X",0,d), x, S*d)
    for node,(heavy,_,a,b) in nodes.items():
        _,l,r = node
        f = x[l:r]
        if not heavy:
            add(node, f, S*len(f))
        else:
            for j,(_,moves,_) in enumerate(segs):
                if a <= max(moves) and b >= min(moves):
                    phase = 0 if len(f) <= 2*K else len(f)-2*K+1
                    add((j,node), f, min(2*K,len(f)), phase)
    T = "".join(chunks) + "$"
    groups = defaultdict(Counter)
    for pos in range(len(T)):
        c = (T[pos:pos+K] if pos+K <= len(T) else T[pos:]+T[:pos+K-len(T)])
        groups[c][T[pos-1]] += 1
    defaults = {c: min(freq, key=lambda a: (-freq[a],a)) for c,freq in groups.items()}
    minority = {p for p in range(len(T)-K+1) if T[p-1] != defaults[T[p:p+K]]}
    if len(T) <= 1600 and (len(T)+K) % 11 == 0:
        check_bwt_extraction(T,K,minority)

    def slot(j, node, p):
        s,l,r = node
        if s == "X" or not nodes[node][0]:
            return offset[node][0] + j*(r-l) + p-l
        if l < p and p+2*K <= r:
            return offset["internal"][0] + j*d + p
        start, phase = offset[j,node]
        return start + (p-l-phase) % (r-l)
    return T, defaults, minority, slot

def reconstruct(rows, masks, defaults, B):
    retained = [key for key,_,keep,_,_ in rows if keep]
    lists = {}
    for K, mask in masks.items():
        selected = defaultdict(dict)
        for i in mask:
            key, color = rows[i][:2]
            selected[key[:K]][key[:2*K]] = color
        lists[K] = selected

    def gap(C, left, right):
        return any(x.startswith(C) and (left is None or x[:len(left)] > left)
                   and (right is None or x[:len(right)] < right) for x in retained)

    def edge(C, witness, rev):
        children = lists.get(len(C), {}).get(C, {})
        if not children:
            return witness
        D = (max if rev else min)(children)
        nonempty = gap(C,D,None) if rev else gap(C,None,D)
        if nonempty:
            return defaults[len(C)][C]
        return edge(D, children[D], rev)

    count = 1
    for K, groups in lists.items():
        for C, children in groups.items():
            A, ds = defaults[K][C], sorted(children)
            colors = []
            for i, D in enumerate(ds):
                if gap(C, ds[i-1] if i else None, D):
                    colors.append((A,A))
                    stats["nonempty_gaps"] += 1
                colors.append((edge(D, children[D], False), edge(D, children[D], True)))
            if gap(C, ds[-1], None):
                colors.append((A,A))
                stats["nonempty_gaps"] += 1
            count += sum(a[1] != b[0] for a,b in zip(colors,colors[1:]))
    top = {k[:B]: a for k,a,*_ in rows}
    prev = None
    for C in sorted(top):
        count += prev is not None and prev != edge(C,top[C],False)
        prev = edge(C,top[C],True)
    return count


def verify(x, B, power, clipped=False):
    d = len(x)
    nodes = {**tree(x,"P"), **tree(x,"S")}
    segs = list(segments(x,B,nodes))
    if clipped:
        # Stress segment clipping and changed defaults on artificially small batches.
        for a in range(1,d,B-1):
            local = []
            for fixed,moves,_ in segs:
                mv = {t:v for t,v in moves.items() if a <= t < a+B-1}
                if not mv:
                    continue
                cores = {}
                for side in next(iter(mv.values())):
                    fs = [m[side] for m in mv.values()]
                    cores[side] = (max(l for _,l,r in fs), min(r for _,l,r in fs))
                local.append((fixed,mv,cores))
            if local:
                run_batch(x,B,power,nodes,local)
                stats["forced_batches"] += 1
        return
    assert [t for _,moves,_ in segs for t in moves] == list(range(1,d))
    run_batch(x,B,power,nodes,segs)


def run_batch(x, B, power, nodes, segs):
    d = len(x)
    H, levels = B, []
    while H < 2*d:
        levels.append(H)
        H *= 2
    snapshots = {(j,t):actual(x,nodes,power,seg,B,t,H)
                 for j,seg in enumerate(segs) for t in seg[1]}
    masks, defaults = defaultdict(dict), {}
    for K in levels:
        T, defaults[K], minority, slot = auxiliary(x,nodes,segs,power,K)
        valid = defaultdict(list)
        for (j,t),rows in snapshots.items():
            mask = set()
            for i,(key,color,keep,node,p) in enumerate(rows):
                pos = slot(j,node,p)
                assert key[:2*K] == T[pos:pos+2*K] and T[pos-1] == color
                if keep:
                    valid[pos].append(t)
                if not keep or pos in minority:
                    mask.add(i)
                if keep and pos in minority:
                    stats["kept_marks"] += 1
            masks[j,t][K] = mask
        for ts in valid.values():
            assert ts == list(range(ts[0],ts[-1]+1))
    for (j,t),rows in snapshots.items():
        got = reconstruct(rows,masks[j,t],defaults,B)
        w = x[t:] + x*power + x[:t]
        want = reference(w)
        assert got == want, (x,B,power,t,got,want)
        stats["cuts"] += 1
        stats["power_cuts"] += power
    stats["schedules"] += 1
    stats["segments"] += len(segs)


def main():
    assert __debug__
    for n in range(2,11):
        for v in product("ab",repeat=n):
            x = "".join(v)
            if lyndon(x):
                stats["binary_lyndon"] += 1
                for B in (1,2,3):
                    for power in (0,1):
                        verify(x,B,power)
    rng = Random(20261227)
    cases = ["a"+"b"*n+"c" for n in (20,31,49,62)]
    cases += ["a" * n + "b" for n in (20,31,49,62)]
    cases += ["a" + "bc"*n + "d" for n in (10,16,24,31)]
    for _ in range(85):
        s = "".join(rng.choices("abcd"[:rng.randint(2,4)], k=rng.randint(13,65)))
        x = min(s[i:]+s[:i] for i in range(len(s)))
        if lyndon(x):
            cases.append(x)
    for i,x in enumerate(cases):
        verify(x,rng.randint(2,5),i%2)
    for i,x in enumerate(cases[:14]):
        verify(x,4,i%2,True)
    print("PASS",dict(sorted(stats.items())))


if __name__ == "__main__":
    main()
