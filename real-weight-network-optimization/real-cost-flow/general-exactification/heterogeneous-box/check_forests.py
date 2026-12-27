"""Check the multiplicity-compressed forest predictor independently of price search.
The planted price has a connected set of tight equations. No actual LP is needed.
A noise adversary changes the planted high-precision measurement by <= 1.
"""
from collections import Counter
from random import Random


def create_forest(vertices):
    return {v:v for v in vertices}


def find(f,v):
    while v != f[v]:
        f[v] = f[f[v]]
        v = f[v]
    return v


def predict(d, lists, stats):
    n_all = sum(sum(values.values()) for values in lists.values())
    j = 1 << (n_all-1).bit_length()
    records = []
    for (s,t), values in lists.items():
        w = sum(values.values())
        half = (w+1)//2
        for c in sorted(values):
            half -= values[c]
            if half <= 0:
                records.append((s,t,c,w))
                break
    grp = list(range(d))
    q = [0]*d
    heads = []
    while j:
        heads.append((j, [(s,t) for s,t,c,w in records if grp[s]!=grp[t]]))
        while len(set(grp))>1:
            live = set(grp)
            while j>=2:
                deg = Counter()
                for s,t,c,w in records:
                    u,v = grp[s],grp[t]
                    if u in live and v in live and u!=v:
                        deg[u] += w
                        deg[v] += w
                rest = {u for u in live if deg[u] >= 4*j}
                if rest == live:
                    break
                live = rest
            if not live:
                break
            b = 1
            while 8*d*d*b <= j:
                b *= 2
            if b>1:
                stats["coarsened_subrounds"] += 1
            T = j//b
            assert T<=8*d*d
            forests = [create_forest(live) for _ in range(T)]
            adj = [{v:[] for v in live} for _ in range(T)]
            original = 0
            for s,t,c,w in records:
                u,v = grp[s],grp[t]
                if u not in live or v not in live or u==v:
                    continue
                original += w
                left = w//b
                for fi,f in enumerate(forests):
                    if left==0:
                        break
                    if find(f,u)==find(f,v):
                        continue
                    f[find(f,v)] = find(f,u)
                    val = c-q[s]+q[t]
                    adj[fi][u].append((v,-val))
                    adj[fi][v].append((u,val))
                    left -= 1
            last = forests[-1]
            anchors = {v:find(last,v) for v in live}
            if j==1:
                assert len(set(anchors.values())) == 1
            increments = {v:[] for v in live}
            for f,g in zip(forests,adj):
                pot = {}
                for v in live:
                    if v in pot:
                        continue
                    pot[v] = 0
                    stack = [v]
                    while stack:
                        a = stack.pop()
                        for w,y in g[a]:
                            if w not in pot:
                                pot[w] = pot[a]+y
                                stack.append(w)
                for u in live:
                    assert find(f,u)==find(f,anchors[u])
                    increments[u].append(pot[u]-pot[anchors[u]])
            moves = {v:sorted(increments[v])[T//2] for v in live}
            after = sum(w for s,t,c,w in records if grp[s] in live and grp[t] in live
                        and anchors[grp[s]] != anchors[grp[t]])
            assert 2*after < original
            stats["subrounds"] += 1
            q = [q[i]+moves.get(g,0) for i,g in enumerate(grp)]
            grp = [anchors.get(g,g) for g in grp]
        j //= 2
    assert len(set(grp))==1
    return [a-q[0] for a in q],heads


def test(rng,stats):
    d = rng.randrange(3,10)
    def huge():
        return rng.randint(-10,10)*(1<<rng.choice([10,35,80,160]))
    p = [0]+[huge() for _ in range(d-1)]
    lists = {}
    for i in range(1,d):
        j = rng.randrange(i)
        lists[i,j] = Counter({p[i]-p[j]:1})
    for _ in range(rng.randint(d,5*d)):
        i,j = rng.sample(range(d),2)
        lists.setdefault((i,j),Counter())[p[i]-p[j]+huge()] += rng.choice([1,3,1<<16,1<<55])
    charges = Counter()
    for _ in range(80):
        q,heads = predict(d, lists, stats)
        stats["predictions"] += 1
        if q==p:
            stats["completed"] += 1
            return
        est = [0]+[v+rng.randint(-1,1) for v in p[1:]]
        deleted = Counter()
        for (i,j),vals in list(lists.items()):
            for c in list(vals):
                if abs(c-est[i]+est[j])>2:
                    assert c!=p[i]-p[j]
                    deleted[i,j] += vals.pop(c)
            if not vals:
                del lists[i,j]
        for j,pairs in heads:
            loss = sum(deleted[ij] for ij in pairs)
            if 4*loss>=j:
                charges[j] += loss
                assert charges[j]<8*j*(d-1)
                stats["charged"] += 1
                break
        else:
            raise AssertionError("no layer charged")
    raise AssertionError("round limit")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    rng,stats = Random(1681),Counter()
    for t in range(250):
        test(rng,stats)
    print(dict(stats))
