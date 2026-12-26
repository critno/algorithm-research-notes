# Independent small-instance verifier for ONLINE-FIXED-THRESHOLD-FACTOR-DP.
# Uses fixed leaf order (all test start keys known only for simplification).
# Exercises local occurrence-path refresh, lazy gap additions, all three tables,
# actual incident-to-low factors and permanent high-induced threshold certificate.
import random, itertools, time
from collections import defaultdict

INF=10**9

def overlap(a,b):
    return max(a[0],b[0])<=min(a[1],b[1])

def brute(cur,ev):
    n=len(cur); g=[(i,j) for i in range(n) for j in range(i) if overlap(cur[i],cur[j])]
    d=[0]*n; ans=[[INF]*n for _ in cur]
    for i,j in g: d[i]+=1;d[j]+=1
    cuts=[]
    for mask in range(1,1<<n):
        c=sum(((mask>>i)^(mask>>j))&1 for i,j in g)
        cuts.append((mask,c))
        for i in range(n):
            for j in range(i):
                if ((mask>>i)^(mask>>j))&1: ans[i][j]=min(ans[i][j],c)
    return g,d,ans,cuts

def ass(B,x): return {v:(x>>i)&1 for i,v in enumerate(B)}
def getmask(B,a): return sum(a[v]<<i for i,v in enumerate(B))

class DP:
    def __init__(self,iv,k):
        self.iv=iv;self.k=k;self.n=len(iv)
        self.pr={v:i for i,v in enumerate(sorted(range(self.n),key=lambda v:(iv[v][0],v)))}
        self.ep=lambda v:2*self.pr[v]
        self.L=1
        while self.L<2*self.n:self.L*=2
        self.F=[set() for _ in range(self.L)]
        self.occ=[defaultdict(int) for _ in iv]
        self.num=2*self.L
        self.low=[0]*self.num;self.high=[0]*self.num
        for i in range(self.L):self.low[self.L+i]=self.high[self.L+i]=i
        for i in range(self.L-1,0,-1):
            self.low[i]=self.low[2*i];self.high[i]=self.high[2*i+1]
        self.b=[() for _ in range(self.num)]
        self.t=[None for _ in range(self.num)]
        self.lazy=[0]*self.num
        self.gw=[0]*self.L
        self.edges=set();self.pins=set();self.highs=set();self.cert=set()
        for i in range(self.num-1,0,-1):self.pull(i)
        self.width=0
    def boundary(self,vars,l,r):
        return tuple(sorted(v for v in vars if self.occ[v] and (min(self.occ[v])<l or max(self.occ[v])>r)))
    def combine(self,B1,T1,B2,T2,b):
        u=tuple(sorted(set(B1)|set(B2)))
        T=[[INF,INF,INF] for _ in range(1<<len(b))]
        for m in range(1<<len(u)):
            a=ass(u,m); l1,r1,m1=T1[getmask(B1,a)];l2,r2,m2=T2[getmask(B2,a)]
            p=getmask(b,a)
            vv=(min(INF,l1+l2),min(INF,r1+r2),min(INF,m1+r2,l1+m2))
            for i in range(3):T[p][i]=min(T[p][i],vv[i])
        return T
    def pull(self,i):
        l,r=self.low[i],self.high[i]
        if i>=self.L:
            fs=self.F[l];vs=tuple(sorted({v for f in fs for v in f[1:]}))
            b=self.boundary(vs,l,r);T=[[INF,INF,INF] for _ in range(1<<len(b))]
            for m in range(1<<len(vs)):
                a=ass(vs,m);cost=sum(a[x]!=a[y] for f,*vw in fs if f=='e' for x,y in [vw])
                phase=[not any(f=='p' and a[v]!=side for f,*vw in fs for v in vw) for side in [0,1]]
                p=getmask(b,a)
                for side in range(2):
                    if phase[side]:T[p][side]=min(T[p][side],cost)
            if l%2==1 and l<2*self.n:T[0][2]=self.gw[l]
            self.b[i]=b;self.t[i]=T
        else:
            b=self.boundary(set(self.b[2*i])|set(self.b[2*i+1]),l,r)
            self.b[i]=b
            self.t[i]=self.combine(self.b[2*i],self.t[2*i],self.b[2*i+1],self.t[2*i+1],b)
    def addtag(self,i,c):
        for z in self.t[i]:
            if z[2]<INF:z[2]+=c
        if i>=self.L:
            if self.low[i]%2==1 and self.low[i]<2*self.n:self.gw[self.low[i]]+=c
        else:self.lazy[i]+=c
    def push(self,i):
        if self.lazy[i]:
            self.addtag(2*i,self.lazy[i]);self.addtag(2*i+1,self.lazy[i]);self.lazy[i]=0
    def rangeadd(self,l,r,c,i=1):
        if r<self.low[i] or self.high[i]<l:return
        if l<=self.low[i] and self.high[i]<=r:self.addtag(i,c);return
        self.push(i);self.rangeadd(l,r,c,2*i);self.rangeadd(l,r,c,2*i+1);self.pull(i)
    def lca(self,x,y):
        x+=self.L;y+=self.L
        while x!=y:x//=2;y//=2
        return x
    def path(self,x):
        while x:yield x;x//=2
    def edit(self,f,add):
        p=max(self.ep(v) for v in f[1:])
        impacted=set(self.path(p+self.L));vs=f[1:]
        for v in vs:
            if self.occ[v]:impacted.update(self.path(self.lca(min(self.occ[v]),max(self.occ[v]))))
        # Propagate all lazy tags on potential old/new LCA paths. Before editing,
        # all new LCAs are ancestors of either touched leaf or old-occurrence LCA
        # except a shrink after deleting an endpoint; collect after occurrence edit,
        # but propagate before table recomputation.
        if add:self.F[p].add(f)
        else:self.F[p].remove(f)
        for v in vs:
            self.occ[v][p]+=1 if add else -1
            if not self.occ[v][p]:del self.occ[v][p]
            if self.occ[v]:impacted.update(self.path(self.lca(min(self.occ[v]),max(self.occ[v]))))
        for i in sorted(impacted):
            if i<self.L:self.push(i)
        for i in sorted(impacted,reverse=True):self.pull(i)
    def new_high(self,v):
        def key(v):return self.iv[v][1],v
        # Simple independent construction of permanent forward lists.
        for u in self.highs:
            if key(u)<key(v) and overlap(self.iv[u],self.iv[v]):
                if sum(a==u for a,b in self.cert)<self.k:
                    self.add_cert(u,v)
        later=sorted([u for u in self.highs if key(v)<key(u) and overlap(self.iv[u],self.iv[v])],key=key)
        for u in later[:self.k]:self.add_cert(v,u)
        self.highs.add(v)
    def add_cert(self,u,v):
        self.cert.add((u,v));a,b=sorted((self.ep(u),self.ep(v)))
        self.rangeadd(a+1,b-1,1)
    def update(self,n,g,d):
        highs={v for v in range(n) if d[v]>=self.k}
        e2={('e',i,j) for i,j in g if i not in highs or j not in highs}
        for f in self.edges-e2:self.edit(f,False)
        for f in e2-self.edges:self.edit(f,True)
        self.edges=e2
        for v in sorted(highs-self.highs):
            self.edit(('p',v),True); self.new_high(v)
        self.width=max(self.width,max(map(len,self.b)))
        assert self.width<=4*self.k
    def query(self,x,y):
        a,b=sorted((self.ep(x),self.ep(y)));l=a+1;r=b-1
        out=[]
        def scan(i):
            ll,rr=self.low[i],self.high[i]
            if r<ll or rr<l:
                out.append((ll,rr,self.b[i],[[v[0],v[1],INF] for v in self.t[i]]));return
            if l<=ll and rr<=r:out.append((ll,rr,self.b[i],self.t[i]));return
            self.push(i);scan(2*i);scan(2*i+1)
        scan(1)
        ll,rr,B,T=out[0]
        for _,rr2,B2,T2 in out[1:]:
            BB=self.boundary(set(B)|set(B2),ll,rr2)
            T=self.combine(B,T,B2,T2,BB); B=BB;rr=rr2
        assert not B
        return T[0][2]
    def check_full(self):
        for i in range(1,self.L):self.push(i)
        old=[[(a,b,c) for a,b,c in t] if t else None for t in self.t]
        bs=self.b[:]
        for i in range(self.num-1,0,-1):self.pull(i)
        for i in range(1,self.num):
            assert old[i]==list(map(tuple,self.t[i])),('table',i,old[i],self.t[i])
            assert bs[i]==self.b[i]

def main():
    rng=random.Random(0xA7D3)
    checks=full=certchecks=0
    t=time.perf_counter();maxB=0
    for case in range(130):
        n=rng.randint(4,10)
        if case%5==0:iv=[(j,j+1) for j in rng.sample(range(n),n)]
        elif case%5==1:iv=[(-j,j) for j in rng.sample(range(n),n)]
        else:
            iv=[]
            for j in range(n):
                a,b=sorted((rng.randint(0,12),rng.randint(0,12)))
                iv.append((a,b))
        ds=[DP(iv,k) for k in range(1,6)]
        for m in range(1,n+1):
            g,d,ans,cuts=brute(iv[:m],None)
            for D in ds:
                D.update(m,g,d)
                maxB=max(maxB,D.width)
                D.check_full();full+=1
                for mask,c in cuts:
                    cc=sum(((mask>>i)^(mask>>j))&1 for _,i,j in D.edges)+sum(((mask>>i)^(mask>>j))&1 for i,j in D.cert)
                    assert (c<D.k)==(cc<D.k)
                    if c<D.k: assert c==cc
                    certchecks+=1
                for i in range(m):
                    for j in range(i):
                        if d[i]<D.k or d[j]<D.k:r=False
                        else:r=D.query(i,j)>=D.k
                        assert r==(ans[i][j]>=D.k),(iv[:m],D.k,i,j,r,ans[i][j])
                        checks+=1
    print('threshold pair checks',checks,'full table rebuild comparisons',full,'cut certificate checks',certchecks,'max boundary',maxB,'seconds',time.perf_counter()-t)
if __name__=='__main__':main()
