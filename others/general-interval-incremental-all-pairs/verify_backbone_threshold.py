import random,time
from verify_fixed_threshold import brute,overlap

def verify(iv,k):
    highs=set();cert=set();gaps={};last_order=[]
    count=0;gapchecks=0
    key=lambda v:(iv[v][0],v)
    fkey=lambda v:(iv[v][1],v)
    for n in range(1,len(iv)+1):
        v=n-1
        now=sorted(range(n),key=key)
        i=now.index(v);gaps[v]=gaps[now[i-1]] if i else 0
        g,d,ans,cuts=brute(iv[:n],None)
        for x in sorted({u for u in range(n) if d[u]>=k}-highs):
            new=[]
            for u in highs:
                if fkey(u)<fkey(x) and overlap(iv[u],iv[x]) and sum(a==u for a,b in cert)<k:new.append((u,x))
            new.extend((x,u) for u in sorted((u for u in highs if fkey(x)<fkey(u) and overlap(iv[u],iv[x])),key=fkey)[:k])
            for a,b in new:
                cert.add((a,b));l,r=sorted((now.index(a),now.index(b)))
                for q in now[l:r]:gaps[q]=min(k,gaps[q]+1)
            highs.add(x)
        for j,u in enumerate(now):
            left=set(now[:j+1]);c=sum((a in left)!=(b in left) for a,b in cert)
            assert gaps[u]==min(k,c)
            gapchecks+=1
        if len(highs)<2:continue
        # Locks force high original == high backbone in every cut <k.
        # Enumerate all remaining assignments: each original variable plus
        # an independent backbone bit for each low. This is exhaustive.
        lows=[u for u in range(n) if u not in highs];backid={u:n+i for i,u in enumerate(lows)}
        for u in highs:backid[u]=u
        E=[(a,b,1) for a,b in g if a not in highs or b not in highs]
        E.extend((backid[a],backid[b],gaps[a]) for a,b in zip(now,now[1:]))
        R={(a,b):k for a in highs for b in highs if a>b}
        for mask in range(1<<(n+len(lows))):
            w=0
            for a,b,c in E:
                if ((mask>>a)^(mask>>b))&1:w+=c
                if w>=k:break
            if w>=k:continue
            for a,b in R:
                if ((mask>>a)^(mask>>b))&1:R[(a,b)]=min(R[(a,b)],w)
        for (a,b),r in R.items():
            assert r==min(k,ans[a][b]),(iv[:n],k,a,b,r,ans[a][b],E)
            count+=1
    return count,gapchecks

def main():
    rng=random.Random(20261226);t=time.perf_counter();tot=gc=0
    for case in range(120):
        n=rng.randint(4,9)
        if case%5==0:iv=[(j,j+1) for j in rng.sample(range(n),n)]
        elif case%5==1:iv=[(-j,j) for j in rng.sample(range(n),n)]
        else:iv=[tuple(sorted((rng.randint(0,12),rng.randint(0,12)))) for _ in range(n)]
        for k in range(1,6):
            a,b=verify(iv,k);tot+=a;gc+=b
    print('backbone capped mincut pair checks',tot,'dynamic gap counter checks',gc,'seconds',time.perf_counter()-t)
if __name__=='__main__':main()
