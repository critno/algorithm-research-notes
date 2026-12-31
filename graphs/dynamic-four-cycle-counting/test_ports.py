"""Small exact test of immutable signed-event tags and the dynamic C4 route.

Uses direct Python integer products in completed warmup chunks instead of
fast matrix multiplication; validates dynamic algebra/branch selection,
not the asymptotic implementation.  Dictionaries stand for persistent maps.
"""
from collections import defaultdict, Counter
from itertools import product
from copy import deepcopy
import random, math, argparse

def add(d,k,v):
    if v:
        z=d.get(k,0)+v
        if z: d[k]=z
        else: d.pop(k,None)

def row(M,u):
    return [(y,w) for (x,y),w in M.items() if x==u]
def col(M,v):
    return [(x,w) for (x,y),w in M.items() if y==v]
def mm(A,B):
    Z={}
    for (x,y),a in A.items():
        for z,b in row(B,y): add(Z,(x,z),a*b)
    return Z
def triple(A,B,C,u,v):
    return sum(a*B.get((x,y),0)*c for x,a in row(A,u) for y,c in col(C,v))

class GlobalPorts:
    """Actual one-port insert/remove/promote, maintained tagged wedge tables."""
    def __init__(self,n,T):
        self.n=n; self.T=T
        self.edge=[{}, {}, {}] # edge -> tuple of one/two tags
        self.light=defaultdict(set);self.heavy=defaultdict(set)
        self.WP={}; self.WQ={}; self.promotions=0
    @staticmethod
    def ports(k,x,y):
        return [(0,y)] if k==0 else ([(1,x)] if k==2 else [(0,x),(1,y)])
    def addtag(self,k,x,y,tags,delta):
        # Called before edge dictionary changes. Other layers unchanged.
        if k==0 and tags[0]=='L':
            for (a,b),bt in self.edge[1].items():
                if a==y and bt[0]=='L':add(self.WP,(bt[1],x,b),delta)
        if k==1:
            if tags[0]=='L':
                for (u,a),at in self.edge[0].items():
                    if a==x and at[0]=='L':add(self.WP,(tags[1],u,y),delta)
            if tags[1]=='L':
                for (b,v),ct in self.edge[2].items():
                    if b==y and ct[0]=='L':add(self.WQ,(tags[0],x,v),delta)
        if k==2 and tags[0]=='L':
            for (a,b),bt in self.edge[1].items():
                if b==x and bt[1]=='L':add(self.WQ,(bt[0],a,y),delta)
    def edit(self,k,x,y,sgn):
        tok=(k,x,y); P=self.ports(k,x,y)
        if sgn==1:
            assert (x,y) not in self.edge[k]
            tags=tuple('L' if len(self.light[p])<self.T else 'H' for p in P)
            self.addtag(k,x,y,tags,1)
            self.edge[k][x,y]=tags
            for p,t in zip(P,tags):(self.light if t=='L' else self.heavy)[p].add(tok)
        else:
            tags=self.edge[k][x,y]
            self.addtag(k,x,y,tags,-1); del self.edge[k][x,y]
            for p,t in zip(P,tags):(self.light if t=='L' else self.heavy)[p].remove(tok)
            for p,t in zip(P,tags):
                if t=='L' and self.heavy[p]:
                    self.promote(p,min(self.heavy[p]))
    def promote(self,p,tok):
        k,x,y=tok
        tags=self.edge[k][x,y]; i=self.ports(k,x,y).index(p)
        assert tags[i]=='H'
        self.addtag(k,x,y,tags,-1)
        tags=list(tags);tags[i]='L';tags=tuple(tags)
        self.edge[k][x,y]=tags
        self.addtag(k,x,y,tags,1)
        self.heavy[p].remove(tok); self.light[p].add(tok)
        self.promotions+=1
    def check(self):
        P={};Q={}
        for (u,x),at in self.edge[0].items():
            if at[0]=='L':
                for (a,y),bt in self.edge[1].items():
                    if a==x and bt[0]=='L':add(P,(bt[1],u,y),1)
        for (x,y),bt in self.edge[1].items():
            if bt[1]=='L':
                for (a,v),ct in self.edge[2].items():
                    if y==a and ct[0]=='L':add(Q,(bt[0],x,v),1)
        assert P==self.WP and Q==self.WQ
        for p in set(self.light)|set(self.heavy):
            assert len(self.light[p])<=self.T
            if self.heavy[p]:assert len(self.light[p])==self.T
        for k,E in enumerate(self.edge):
            for (x,y),tags in E.items():
                for p,t in zip(self.ports(k,x,y),tags):
                    assert (k,x,y) in (self.light if t=='L' else self.heavy)[p]

class Warmup:
    """Fixed A,C, actual signed B chunks. Finish old chunk after next T arrivals.
    Direct mm in tests stands for the analyzed scheduled computation."""
    def __init__(self,A,C,T,H,n):
        self.A=A;self.C=C;self.T=T;self.H=H;self.n=n
        self.t=max(1,T//H)
        self.Ad=[len(row(A,u)) for u in range(n)]
        self.Cd=[len(col(C,v)) for v in range(n)]
        self.Ahi={u for u in range(n) if self.Ad[u]>T}
        self.Chi={v for v in range(n) if self.Cd[v]>T}
        self.Amed={u for u in range(n) if self.Ad[u]>=H}
        self.Cmed={v for v in range(n) if self.Cd[v]>=H}
        self.Al={u for u in range(n) if self.Ad[u]<H}
        self.Cl={v for v in range(n) if self.Cd[v]<H}
        self.Ab={u for u in self.Al if self.Ad[u]**2>T}
        self.Cb={v for v in self.Cl if self.Cd[v]**2>T}
        self.full={};self.pending=[];self.chunk=[]
        self.AL={};self.CR={};self.HH={};self.SL={};self.SR={};self.DL={};self.DR={}
        self.queries=Counter()
    def process(self,ev):
        x,y,s=ev;add(self.full,(x,y),s);self.chunk.append(ev)
        if len(self.chunk)==self.T:
            if self.pending:self.finish(self.pending)
            self.pending,self.chunk=self.chunk,[]
    def finish(self,chunk):
        dx=Counter(x for x,y,s in chunk);dy=Counter(y for x,y,s in chunk)
        B={};S1={};S2={};D={}
        for x,y,s in chunk:
            add(B,(x,y),s)
            add(S1 if dx[x]<=self.t else S2 if dy[y]<=self.t else D,(x,y),s)
        def leftset(Q,U):return {(u,v):w for (u,v),w in Q.items() if u in U}
        def rightset(Q,V):return {(u,v):w for (u,v),w in Q.items() if v in V}
        E=mm(leftset(self.A,self.Amed),B);F=mm(B,rightset(self.C,self.Cmed))
        data=[(self.AL,E),(self.CR,F),
              (self.HH,mm(leftset(E,self.Ahi),rightset(self.C,self.Chi))),
              (self.SL,mm(leftset(self.A,self.Al),S1)),
              (self.SR,mm(S2,rightset(self.C,self.Cl))),
              (self.DL,mm(leftset(self.A,self.Ab),D)),
              (self.DR,mm(D,rightset(self.C,self.Cb)))]
        for table,U in data:
            for e,w in U.items():add(table,e,w)
    def query(self,u,v):
        al,cl=self.Ad[u],self.Cd[v]
        if u in self.Al and v in self.Cl and al*cl<=self.T:
            self.queries['direct']+=1;return triple(self.A,self.full,self.C,u,v)
        z=sum(s*self.A.get((u,x),0)*self.C.get((y,v),0) for x,y,s in self.pending+self.chunk)
        if u in self.Ahi and v in self.Chi:
            self.queries['HH']+=1;return z+self.HH.get((u,v),0)
        if u in self.Amed:
            self.queries['HL']+=1;return z+sum(self.AL.get((u,y),0)*c for y,c in col(self.C,v))
        if v in self.Cmed:
            self.queries['LH']+=1;return z+sum(a*self.CR.get((x,v),0) for x,a in row(self.A,u))
        self.queries['LL-hard']+=1
        z+=sum(self.SL.get((u,y),0)*c for y,c in col(self.C,v))+sum(a*self.SR.get((x,v),0) for x,a in row(self.A,u))
        if u in self.Ab:z+=sum(self.DL.get((u,y),0)*c for y,c in col(self.C,v))
        else:
            assert v in self.Cb
            z+=sum(a*self.DR.get((x,v),0) for x,a in row(self.A,u))
        return z

# A: (old/recent, outer L/H, x L/H or N/R)
# B: (old/recent, x tag, y tag)
# C: (old/recent, y tag, outer L/H)
AKEYS=[(i,a,b) for i in (0,1) for a in 'LH' for b in ('LH' if i==0 else 'NR')]
BKEYS=[(i,a,b) for i in (0,1) for a,b in product(('LH' if i==0 else 'NR'),repeat=2)]
CKEYS=[(i,a,b) for i in (0,1) for a in ('LH' if i==0 else 'NR') for b in 'LH']
small=lambda t:t in 'LN'
def xtype(a,b):
    return 'R' if 'R' in (a,b) else ('D' if 'H' in (a,b) else 'L')

class Epoch:
    """The actual update route and constant-size product decomposition."""
    def __init__(self,G,T,H):
        self.G=deepcopy(G);self.n=G.n;self.T=T;self.H=H
        self.A={k:{} for k in AKEYS};self.B={k:{} for k in BKEYS};self.C={k:{} for k in CKEYS}
        self.old=[{e:1 for e in E} for E in G.edge]
        self.ahi={u for u in range(self.n) if len(row(self.old[0],u))>T};self.chi={v for v in range(self.n) if len(col(self.old[2],v))>T}
        for (u,x),(tag,) in G.edge[0].items():self.A[0,'H' if u in self.ahi else 'L',tag][u,x]=1
        for (x,y),(p,q) in G.edge[1].items():self.B[0,p,q][x,y]=1
        for (y,v),(tag,) in G.edge[2].items():self.C[0,tag,'H' if v in self.chi else 'L'][y,v]=1
        self.dx={x for x in range(self.n) if G.heavy[0,x]};self.dy={y for y in range(self.n) if G.heavy[1,y]}
        self.ah1=set();self.ch1=set();self.rx=set();self.ry=set()
        self.ap=Counter();self.cp=Counter();self.xp=Counter();self.yp=Counter()
        self.WP={};self.WQ={};self.HH={};self.DD={}
        for a in AKEYS:
            for b in BKEYS:
                if small(a[2]) and small(b[1]) and (a[0] or b[0]):self.WP[a,b]={}
                if b[0]==0 and (a[0]==0 or a[2]=='N'):
                    aa={e:w for e,w in self.A[a].items() if e[1] in self.dx}
                    bb={e:w for e,w in self.B[b].items() if e[0] in self.dx and e[1] in self.dy}
                    self.DD[a,b]=mm(aa,bb)
        for b in BKEYS:
            for c in CKEYS:
                if small(b[2]) and small(c[1]) and (b[0] or c[0]):self.WQ[b,c]={}
        for a,b,c in product(AKEYS,BKEYS,CKEYS):
            if self.is_triple(a,b,c):self.HH[a,b,c]={}
        self.oldhh={(u,v):triple(*self.old,u,v) for u in self.ahi for v in self.chi}
        self.warm=Warmup(self.old[0],self.old[2],T,H,self.n)
        self.queries=Counter(); self.edits=[]
    @staticmethod
    def is_triple(a,b,c):
        return (a[0] or c[0]) and a[1]=='H' and c[2]=='H' and small(a[2]) and small(b[1]) and small(b[2]) and small(c[1])
    def wp(self,a,b,u,y):
        if a[0]==b[0]==0:
            return (self.G.WP.get((b[2],u,y),0) if (u in self.ahi)==(a[1]=='H') else 0)
        return self.WP[a,b].get((u,y),0)
    def wq(self,b,c,x,v):
        if b[0]==c[0]==0:
            return (self.G.WQ.get((b[1],x,v),0) if (v in self.chi)==(c[2]=='H') else 0)
        return self.WQ[b,c].get((x,v),0)
    def hA(self,a):return self.ah1 if a[0] else self.ahi
    def hC(self,c):return self.ch1 if c[0] else self.chi
    def newtag(self,D,v,tail,normal='N',late='R'):
        D[v]+=1
        if D[v]>self.T:tail.add(v);return late
        return normal
    def edit(self,k,u,v,s):
        self.edits.append((k,u,v,s))
        if k==0:
            a=(1,self.newtag(self.ap,u,self.ah1,'L','H'),self.newtag(self.xp,v,self.rx))
            # unaffected opposite wedge used by real triple update
            for (aa,b,c),tab in self.HH.items():
                if aa==a:
                    for z in self.hC(c):add(tab,(u,z),s*self.wq(b,c,v,z))
            for (aa,b),tab in self.WP.items():
                if aa==a:
                    for y,w in row(self.B[b],v):add(tab,(u,y),s*w)
            for (aa,b),tab in self.DD.items():
                if aa==a and v in self.dx:
                    for y in self.dy:add(tab,(u,y),s*self.B[b].get((v,y),0))
            add(self.A[a],(u,v),s)
        elif k==1:
            b=(1,self.newtag(self.xp,u,self.rx),self.newtag(self.yp,v,self.ry))
            for (a,bb,c),tab in self.HH.items():
                if bb==b:
                    for z in self.hA(a):
                        for w in self.hC(c):add(tab,(z,w),s*self.A[a].get((z,u),0)*self.C[c].get((v,w),0))
            for (a,bb),tab in self.WP.items():
                if bb==b:
                    for z,w in col(self.A[a],u):add(tab,(z,v),s*w)
            for (bb,c),tab in self.WQ.items():
                if bb==b:
                    for z,w in row(self.C[c],v):add(tab,(u,z),s*w)
            add(self.B[b],(u,v),s);self.warm.process((u,v,s))
        else:
            c=(1,self.newtag(self.yp,u,self.ry),self.newtag(self.cp,v,self.ch1,'L','H'))
            for (a,b,cc),tab in self.HH.items():
                if cc==c:
                    for z in self.hA(a):add(tab,(z,v),s*self.wp(a,b,z,u))
            for (b,cc),tab in self.WQ.items():
                if cc==c:
                    for x,w in col(self.B[b],u):add(tab,(x,v),s*w)
            add(self.C[c],(u,v),s)
    def query(self,u,v):
        z=self.warm.query(u,v)
        oldhh=(u in self.ahi and v in self.chi)
        if oldhh:z+=self.oldhh[u,v]
        for a,b,c in product(AKEYS,BKEYS,CKEYS):
            if (a[0],b[0],c[0])==(0,1,0):continue
            if not (a[0] or b[0] or c[0]) and oldhh:continue
            # skip impossible old outer row class before querying frozen wedge
            if a[0]==0 and ((u in self.ahi)!=(a[1]=='H')):continue
            if c[0]==0 and ((v in self.chi)!=(c[2]=='H')):continue
            if not self.A[a] or not self.B[b] or not self.C[c]:continue
            x=xtype(a[2],b[1]);y=xtype(b[2],c[1])
            X=self.rx if x=='R' else self.dx; Y=self.ry if y=='R' else self.dy
            if x!='L' and y!='L':
                if 'R' in (x,y):
                    self.queries['Rnonlocal']+=1
                    z+=sum(self.A[a].get((u,p),0)*self.B[b].get((p,q),0)*self.C[c].get((q,v),0) for p in X for q in Y)
                else:
                    assert b[0]==0 # B recent => 010 or no D at recent/recent connector
                    self.queries['DD']+=1
                    z+=sum(self.DD[a,b].get((u,q),0)*self.C[c].get((q,v),0) for q in Y)
            elif y=='L' and x!='L':
                self.queries['XL']+=1
                z+=sum(self.A[a].get((u,p),0)*self.wq(b,c,p,v) for p in X)
            elif x=='L' and y!='L':
                self.queries['LY']+=1
                z+=sum(self.wp(a,b,u,q)*self.C[c].get((q,v),0) for q in Y)
            elif a[1]=='L':
                self.queries['LL-left']+=1
                z+=sum(w*self.wq(b,c,p,v) for p,w in row(self.A[a],u))
            elif c[2]=='L':
                self.queries['LL-right']+=1
                z+=sum(self.wp(a,b,u,q)*w for q,w in col(self.C[c],v))
            else:
                self.queries['LL-HH']+=1
                z+=self.HH[a,b,c].get((u,v),0)
        return z
    def check(self):
        for (a,b),W in self.WP.items():assert W==mm(self.A[a],self.B[b]),('WP',a,b)
        for (b,c),W in self.WQ.items():assert W==mm(self.B[b],self.C[c]),('WQ',b,c)
        for (a,b,c),W in self.HH.items():assert W==mm(mm(self.A[a],self.B[b]),self.C[c]),('HH',a,b,c)
        for (a,b),W in self.DD.items():
            aa={e:w for e,w in self.A[a].items() if e[1] in self.dx}
            bb={e:w for e,w in self.B[b].items() if e[0] in self.dx and e[1] in self.dy}
            assert W==mm(aa,bb),('DD',a,b)
        # Frozen table restriction with outer class selected by endpoint row.
        for a,b in product(AKEYS,BKEYS):
            if a[0]==b[0]==0 and small(a[2]) and small(b[1]):
                Q=mm(self.A[a],self.B[b])
                for u,y in product(range(self.n),repeat=2):assert self.wp(a,b,u,y)==Q.get((u,y),0)
        for b,c in product(BKEYS,CKEYS):
            if b[0]==c[0]==0 and small(b[2]) and small(c[1]):
                Q=mm(self.B[b],self.C[c])
                for x,v in product(range(self.n),repeat=2):assert self.wq(b,c,x,v)==Q.get((x,v),0)
        for u,v in product(range(self.n),repeat=2):
            assert self.warm.query(u,v)==triple(self.old[0],self.warm.full,self.old[2],u,v),('warmup',u,v)

def run(seed,trials,n,steps):
    rng=random.Random(seed);prom=0; updates=0; checks=0;counts=Counter();wcounts=Counter();flips=0;negatives=0
    for tr in range(trials):
        T=rng.randint(3, min(7,n-1));H=rng.randint(2,T)
        portcap=rng.randint(2,T+1) # different global cap vs small epoch T
        D=GlobalPorts(n,portcap)
        for k,u,v in product(range(3),range(n),range(n)):
            if rng.random()<rng.choice([.12,.35,.65,.85]):D.edit(k,u,v,1)
        D.check()
        E=Epoch(D,T,H); E.check()
        # One old context and one private context with delayed replay.
        P=None;buf=[]
        for j in range(steps):
            if j==steps//3:
                P=Epoch(D,T,H);buf=[]
            # frequent repeats, many B updates, dense centers
            k=rng.choices([0,1,2],weights=[2,5,2])[0]
            u=rng.randrange(n) if rng.random()<.6 else 0
            v=rng.randrange(n) if rng.random()<.6 else 0
            s=-1 if (u,v) in D.edge[k] else 1
            if s==-1:negatives+=1
            if any(e[:3]==(k,u,v) for e in E.edits):flips+=1
            D.edit(k,u,v,s);updates+=1
            E.edit(k,u,v,s)
            if P:
                buf.append((k,u,v,s))
                if j>=steps//2:
                    for _ in range(min(2,len(buf))):P.edit(*buf.pop(0))
            if j%7==0:D.check();E.check()
            A,B,C=[{e:1 for e in Q} for Q in D.edge]
            for _ in range(3):
                a,b=rng.randrange(n),rng.randrange(n);ans=triple(A,B,C,a,b)
                got=E.query(a,b)
                assert got==ans,(tr,j,a,b,got,ans)
                if P and not buf:assert P.query(a,b)==ans
                checks+=1
            if j==3*steps//4 and P and not buf:
                counts.update(E.queries);wcounts.update(E.warm.queries)
                E=P;P=None
        E.check();D.check();counts.update(E.queries);wcounts.update(E.warm.queries)
        assert not P or not buf
        prom+=D.promotions
    print('seed',seed,'trials',trials,'n',n,'updates',updates,'exact random queries',checks,'negative edits',negatives,'repeated edits',flips,'global promotions',prom)
    print('routes',dict(counts));print('warmup',dict(wcounts))

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--seed',type=int,default=20261231);p.add_argument('--trials',type=int,default=30);p.add_argument('--n',type=int,default=8);p.add_argument('--steps',type=int,default=100)
    a=p.parse_args();run(a.seed,a.trials,a.n,a.steps)
