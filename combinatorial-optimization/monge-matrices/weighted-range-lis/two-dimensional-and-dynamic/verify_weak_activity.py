import random
from itertools import product
rng=random.Random(20261227)
def tab(word,weights,n):
    # index [floor][cap]
    out=[]
    for a in range(n+1):
        d=[0]*(n+1)
        for z in word:
            if z>a:
                v=weights[z]+d[z-1]
                for t in range(z,n+1): d[t]=max(d[t],v)
        out.append(d)
    return out
def test(n):
    perm=list(range(1,n+1));rng.shuffle(perm)
    cut=rng.randrange(n+1)
    W=[0]+[rng.randrange(0,40) for _ in range(n)]
    prefix=[0]
    for w in W[1:]: prefix.append(prefix[-1]+w)
    R=[n+1-z for z in perm[cut:]]
    WR=[0]+W[:0:-1];PR=[0]
    for w in WR[1:]: PR.append(PR[-1]+w)
    left=perm[rng.randrange(cut+1):cut]
    floor=rng.randrange(n+1)
    # full suffix-band envelope is enough, also test restricted starting band
    hi=rng.randrange(floor,n+1)
    f=[0]*(n+1)
    for j,z in enumerate(left):
        if floor<z<=hi:
            s=tab(left[j+1:],W,n)[z]
            for t in range(z,n+1): f[t]=max(f[t],W[z]+s[t])
    G=[];P=[];bonus=prefix[-1]+1
    for x in range(len(R)+1):
        mat=tab(list(reversed(R[:x])),WR,n)
        g=[[PR[min(y,v)]+mat[y][v] for v in range(n+1)] for y in range(n+1)]
        G.append(g)
        P.append([[f[t]+(bonus if f[t]>f[t-1] else 0)+g[y][n-t] for t in range(1,n+1)] for y in range(n+1)])
    # decode exact winner vs brute split for all floor-bound caps
    for x,y in product(range(len(R)+1),range(n+1)):
        b=n-y
        if b<floor:continue
        brute=max(f[t]+tab(list(reversed(R[:x])),WR,n)[y][n-t] for t in range(floor,b+1))
        decoded=max(G[x][y][n-floor]-PR[y], max(P[x][y])-bonus-PR[y])
        assert decoded==brute,(perm,W,cut,floor,hi,x,y,brute,decoded)
    cnt=0
    # choose random site interval and test all subintervals
    li=rng.randrange(n); ri=rng.randrange(li,n)
    maxs=[[max(row[li:ri+1]) for row in rows] for rows in P]
    for a in range(li,ri+1):
        for c in range(a,ri+1):
            active=[]
            for x in range(len(R)+1):
                ys=[y for y in range(n+1) if max(P[x][y][a:c+1])==maxs[x][y]]
                if ys: active.append((x,ys[0]))
                prefix_y=[y for y in range(n+1) if max(P[x][y][li:c+1])==maxs[x][y]]
                if prefix_y:
                    y=prefix_y[0]
                    assert bool(ys)==(max(P[x][y][a:c+1])==maxs[x][y])
                else: assert not ys
            if not active:continue
            assert active[-1][0]-active[0][0]+1==len(active)
            xw,yw=active[-1];t=next(z for z in range(a,c+1) if P[xw][yw][z]==maxs[xw][yw])+1
            for x in range(xw+1):
                for y in range(n+1):
                    delta=[(G[xw][yw][v]-G[xw][yw][v-1])-(G[x][y][v]-G[x][y][v-1]) for v in range(n-t+1,n+1)]
                    sign=next((v for v in delta if v),0)
                    leftwin=max(P[x][y][li:t]) if li<t else -1
                    rightwin=max(P[x][y][t-1:ri+1]) if t-1<=ri else -1
                    if sign<0:
                        assert leftwin==maxs[x][y]
                    else:
                        assert rightwin==maxs[x][y]
                    cnt+=1
    return cnt
total=0
for i in range(4000):
    total+=test(rng.randrange(2,13))
print("4000 random weighted permutations including zero weights; direction/weak activity comparisons:",total)
