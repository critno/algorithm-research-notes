"""Exact small-graph tests of row-pair table and asynchronous snapshot semantics.
Schoolbook integer products and immutable copied row sets replace the asymptotic kernels.
"""
from itertools import combinations, product
from collections import Counter, defaultdict, deque
import random, math

stats = Counter()

def edge(a,b): return (a,b) if a<b else (b,a)
def edge_set(adj):
    return [(a,b) for a in range(len(adj)) for b in adj[a] if a<b]
def clone(g): return [set(s) for s in g]
def edit(g,a,b,s):
    assert a!=b and ((b in g[a])==(s==-1))
    if s==1: g[a].add(b); g[b].add(a)
    else: g[a].remove(b); g[b].remove(a)
def direct(g,u,v):
    return sum(b in g[a] for a,b in combinations(g[u]&g[v],2))
def total(g):
    return sum(all(b in g[a] for a,b in combinations(S,2)) for S in combinations(range(len(g)),4))

def pair_scan(g,H,U,V):
    S=U&V; Q=0; R=dict.fromkeys(H,0)
    for a,b in edge_set(g):
        if a in S and b in S: Q+=1
        if a in H: R[a]+=int(b in S)
        if b in H: R[b]+=int(a in S)
    return Q,R

def base_tables(g,H):
    Q={(u,v):0 for u in H for v in H}
    R={(u,v):dict.fromkeys(H,0) for u in H for v in H}
    # Light pivot R (all ordered triples)
    for w in range(len(g)):
        if w not in H:
            for u,v,y in product(g[w]&H,repeat=3): R[u,v][y]+=1
    # High matrix product, naive
    hi={}
    for u,v in Q:
        Z=g[u]&g[v]&H
        hi[u,v]={y:len(g[y]&Z) for y in H}
        for y in H:R[u,v][y]+=hi[u,v][y]
        Q[u,v]=sum(hi[u,v][z] for z in Z)//2
    # canonically assigned light endpoint of each remaining internal edge
    for a,b in edge_set(g):
        if a in H and b in H: continue
        if a in H: a,b=b,a
        for u,v in product(g[a]&H,repeat=2):
            Q[u,v]+=int(u in g[b] and v in g[b])
    for u,v in Q: assert (Q[u,v],R[u,v])==pair_scan(g,H,g[u],g[v])
    return {(u,v):(Q[u,v],R[u,v]) for u,v in Q}

def row_tables(g,H,U):
    Q=dict.fromkeys(H,0); R={v:dict.fromkeys(H,0) for v in H}
    for w in U:
        if w not in H:
            for v,y in product(g[w]&H,repeat=2): R[v][y]+=1
    # square high product, naive
    for v in H:
        Z=U&g[v]&H; hi={y:len(g[y]&Z) for y in H}
        for y in H:R[v][y]+=hi[y]
        Q[v]=sum(hi[z] for z in Z)//2
    for a,b in edge_set(g):
        if a not in U or b not in U or (a in H and b in H): continue
        if a in H:a,b=b,a
        for v in g[a]&H:Q[v]+=int(v in g[b])
    for v in H: assert (Q[v],R[v])==pair_scan(g,H,U,g[v])
    return {v:(Q[v],R[v]) for v in H}

class Version:
    def __init__(self,ident,u,row,birth,prior,epoch):
        self.id=ident; self.u=u; self.row=frozenset(row); self.birth=birth
        self.due=birth+epoch.L; self.ready=False; self.activated=False
        self.base={}; self.pairs={}
        self.steps_done=0
        # generator schedules real logical subcomputations, prior count frozen
        self.prior=prior
        self.todo=self.build(epoch)
        self.budget=math.ceil((1+len(prior))/epoch.L)
    def build(self,E):
        self.base=row_tables(E.A0,E.H,self.row)
        yield
        for w in self.prior:
            self.pairs[w.id]=pair_scan(E.A0,E.H,self.row,w.row)
            yield
    def service(self):
        for _ in range(self.budget):
            if self.ready: return
            try:next(self.todo);self.steps_done+=1
            except StopIteration:self.ready=True
        # Need detect exact completion without running a new work unit at the cap.
        if self.steps_done==1+len(self.prior):
            try:next(self.todo);raise AssertionError('bad logical job unit count')
            except StopIteration:self.ready=True

class Epoch:
    def __init__(self,g,T,L):
        self.g=clone(g); self.A0=clone(g);self.T=T;self.L=L
        self.H={u for u,N in enumerate(g) if len(N)>T}
        self.base=base_tables(g,self.H);self.hist=defaultdict(list)
        self.log=[];self.created=[];self.active={};self.pending={}
    def query(self,u,v):
        U=self.active.get(u);V=self.active.get(v)
        if (U is None and u not in self.H) or (V is None and v not in self.H):
            w=u if U is None and u not in self.H else v
            assert len(self.g[w])<=self.T+2*self.L
            stats['light_direct']+=1
            return direct(self.g,u,v)
        Ut=U.row if U else self.A0[u]; Vt=V.row if V else self.A0[v]
        du=self.hist[u][U.birth if U else 0:]
        dv=self.hist[v][V.birth if V else 0:]
        assert len(du)<=2*self.L and len(dv)<=2*self.L
        if not U and not V:
            q,r=self.base[u,v];stats['base_base']+=1
        elif U and V:
            hi,lo=(U,V) if U.id>V.id else (V,U)
            assert hi.ready and lo.ready and lo.id in hi.pairs
            q,r=hi.pairs[lo.id];stats['new_new']+=1
        elif U:
            q,r=U.base[v];stats['new_base']+=1
        else:
            q,r=V.base[u];stats['new_base']+=1
        z=Ut&Vt;x=self.g[u]&self.g[v]
        cand={w for w,s in du+dv}
        d={w:int(w in x)-int(w in z) for w in cand}
        d={w:s for w,s in d.items() if s}
        assert set(d)==(set(x)^set(z))
        for y,s in d.items():
            if y in self.H: R=r[y];stats['heavy_R']+=1
            else: R=len(self.A0[y]&z);stats['low_R']+=1
            q+=s*R;stats['positive_delta' if s>0 else 'negative_delta']+=1
        q+=sum(d[a]*d[b] for a,b in combinations(d,2) if b in self.A0[a])
        q+=sum(s for a,b,s in self.log if a in x and b in x)
        return q
    def check(self,u,v):
        a=self.query(u,v);b=direct(self.g,u,v)
        assert a==b,(u,v,a,b,self.g,self.A0,self.log)
        stats['queries']+=1
        return a
    def update(self,u,v,s):
        edit(self.g,u,v,s)
        if any((a,b)==edge(u,v) for a,b,_ in self.log):stats['repeated_edge']+=1
        self.log.append((*edge(u,v),s))
        stats['updates']+=1; stats['delete' if s<0 else 'insert']+=1
        self.hist[u].append((v,s));self.hist[v].append((u,s))
        # Deterministic creation order; old pending jobs finish first.
        for a in sorted((u,v)):
            birth=len(self.hist[a])
            if a in self.pending:
                z=self.pending[a];z.service()
                if birth==z.due:
                    assert z.ready
                    if any(w.id>z.id and w.activated for w in self.created):
                        stats['activation_order_inversion']+=1
                    z.activated=True;self.active[a]=z;del self.pending[a]
                    stats['activate']+=1
            if birth%self.L==0:
                assert a not in self.pending
                ver=Version(len(self.created),a,self.g[a],birth,tuple(self.created),self)
                self.created.append(ver);self.pending[a]=ver;stats['create']+=1
        for a in (u,v):
            assert len(self.hist[a])-(self.active[a].birth if a in self.active else 0)<=2*self.L

def run_epoch_trials():
    rng=random.Random(134907)
    for rep in range(120):
        n=rng.randrange(5,12);T=rng.randrange(1,4);L=rng.randrange(1,5)
        g=[set() for _ in range(n)]
        for u,v in combinations(range(n),2):
            if rng.random()<.5: edit(g,u,v,1)
        E=Epoch(g,T,L);ct=total(g)
        for i in range(60):
            u,v=rng.sample(range(n),2);s=-1 if v in E.g[u] else 1
            q=E.check(u,v);ct+=s*q
            E.update(u,v,s)
            assert ct==total(E.g)
            for _ in range(3):E.check(*rng.sample(range(n),2))
    # Explicit reverse activation order: 0 creates, 1 creates and activates,
    # then 0 activates; query uses later-created version's already built pair.
    E=Epoch([set() for _ in range(8)],1,2)
    for a,b in [(0,2),(0,3),(1,4),(1,5),(1,6),(1,7),(0,4),(0,5)]:
        E.check(a,b);E.update(a,b,1)
        for u,v in combinations(range(8),2):E.check(u,v)
    assert E.active[0].id<E.active[1].id

def run_global_buffer_trials():
    rng=random.Random(6292)
    for rep in range(80):
        n=rng.randrange(5,11);g=[set() for _ in range(n)]
        pub=Epoch(g,2,2);ct=0
        for phase in range(10):
            P=2*rng.randrange(2,7)
            # Setup is eager only in this test; it is hidden until first half ends.
            priv=Epoch(g,rng.randrange(1,4),rng.randrange(1,5));queue=deque()
            for t in range(P):
                u,v=rng.sample(range(n),2);s=-1 if v in g[u] else 1
                q=pub.check(u,v);ct+=s*q;pub.update(u,v,s)
                edit(g,u,v,s);assert pub.g==g and ct==total(g)
                queue.append((u,v,s))
                if t>=P//2:
                    for _ in range(2):
                        assert queue
                        a,b,c=queue.popleft();priv.check(a,b);priv.update(a,b,c)
            assert not queue and pub.g==priv.g==g
            pub=priv;stats['switch']+=1
            for u,v in combinations(range(n),2):pub.check(u,v)

if __name__=='__main__':
    run_epoch_trials();run_global_buffer_trials()
    for k in sorted(stats):print(k,stats[k])
    for k in ['activation_order_inversion','base_base','new_base','new_new','light_direct','heavy_R','low_R','positive_delta','negative_delta','switch','repeated_edge']: assert stats[k]>0
    print('ALL EXACT CHECKS PASSED')
