"""Tests true deferred hard-edit contributions, paw and simple 3-path formulas.
Uses logical snapshots/schoolbook rectangular products; proofs account asymptotic kernels.
"""
from test_weighted import Service,clone,adj_edit,direct,key
from collections import Counter,deque
from itertools import combinations
from math import ceil
import random
CT=Counter()
def tdirect(g,u):
    return sum(b in g[a] for a,b in combinations(g[u],2))
def triangles(g):
    return [(a,b,c) for a,b,c in combinations(range(len(g)),3)
            if b in g[a] and c in g[a] and c in g[b]]
def paws(g):
    return sum(sum(len(g[u]-set(tri)) for u in tri) for tri in triangles(g))
def paths(g):
    # Independent direct enumeration by middle edge, explicit distinct endpoints
    return sum(a!=b for u in range(len(g)) for v in g[u] if u<v
               for a in g[u]-{v} for b in g[v]-{u})

class TriFlush:
    def __init__(self,S):
        self.A0=S.base_graph
        self.R0=set(S.base_centers)
        self.rows=tuple(S.tracked)
        self.H=tuple(S.high)
        self.log=S.hard
        self.touched=S.touched
        self.birth=dict(S.birth)
        self.old=S.Bcum;self.new={}
        self.B=Counter()
        for a,b,s,t,G in self.log:
            self.B[a,b]+=s; self.B[b,a]+=s
        self.i=0;self.steps=0
        self.budget=ceil(len(self.rows)/S.K)
    def compute(self,u):
        if u not in self.R0:
            CT['new_center_rows']+=1
            return sum(s*int(a in G[u] and b in G[u]) for a,b,s,t,G in self.log if t>self.birth[u])
        X=self.A0[u]&set(self.H)
        Y={w:sum(self.B[a,w] for a in X) for w in self.H}
        z=sum(Y[w] for w in X)
        assert z%2==0
        q=z//2
        assert q==sum(s*int(a in X and b in X) for a,b,s,t,G in self.log)
        if u in self.touched:
            CT['changed_old_rows']+=1
            q+=sum(s*(int(a in G[u] and b in G[u])-int(a in X and b in X)) for a,b,s,t,G in self.log)
        else:CT['unchanged_old_rows']+=1
        assert q==sum(s*int(a in G[u] and b in G[u]) for a,b,s,t,G in self.log)
        return q
    def step(self,S):
        for _ in range(min(self.budget,len(self.rows)-self.i)):
            u=self.rows[self.i];self.new[u]=self.old.get(u,0)+self.compute(u);self.i+=1
        self.steps+=1
        if self.steps==S.K:
            assert self.i==len(self.rows)
            S.Bcum=self.new;CT['chunk_commit']+=1
            return True
        return False

class TriService:
    def __init__(self,g,T,D,K):
        self.g=clone(g);self.T=T;self.D=D;self.K=K
        self.high=[u for u in range(len(g)) if len(g[u])>T]
        self.tracked=[u for u in range(len(g)) if len(g[u])>D]
        self.birth={u:0 for u in self.tracked};self.E={u:0 for u in self.tracked}
        # Actual orientation-based enumeration, not direct per-vertex counts
        rank=lambda u:(len(g[u]),u)
        for u in range(len(g)):
            out=[a for a in g[u] if rank(u)<rank(a)]
            for a,b in combinations(out,2):
                if b in g[a]:
                    for v in (u,a,b):
                        if v in self.E:self.E[v]+=1
        assert all(self.E[u]==tdirect(g,u) for u in self.tracked)
        self.Bcum={};self.base_graph=clone(g);self.base_centers=tuple(self.tracked)
        self.hard=[];self.touched=set();self.flush=None;self.clock=0
    def query(self,u):
        if u not in self.birth:
            assert len(self.g[u])<2*self.D
            CT['untracked_query']+=1
            return tdirect(self.g,u)
        q=self.E[u]+self.Bcum.get(u,0)
        for a,b,s,t,G in self.hard+([] if self.flush is None else self.flush.log):
            if t>self.birth[u]:q+=s*int(a in G[u] and b in G[u])
        CT['tracked_query']+=1
        return q
    def check(self,u):
        got=self.query(u);want=tdirect(self.g,u)
        assert got==want,(u,got,want,self.g,self.tracked,self.high,self.hard,self.birth,self.E,self.Bcum,self.clock)
        CT['vertex_queries']+=1
    def update(self,u,v,s,c):
        assert c==len(self.g[u]&self.g[v])
        t=self.clock+1
        for w in (u,v):
            if w in self.E:self.E[w]+=s*c
        if u in self.high and v in self.high:
            self.hard.append((u,v,s,t,clone(self.g)));CT['hard_event']+=1
            if any(key(a,b)==key(u,v) for a,b,*_ in self.hard[:-1]):CT['repeated_hard']+=1
        else:
            w=u if u not in self.high else v
            assert len(self.g[w])<2*self.T
            for w in self.g[u]&self.g[v]:
                if w in self.E:self.E[w]+=s
            CT['easy_event']+=1
        adj_edit(self.g,u,v,s);self.touched.update((u,v))
        for w in sorted((u,v)):
            if w not in self.high and len(self.g[w])==2*self.T:
                self.high.append(w);CT['high_birth']+=1
            if w not in self.birth and len(self.g[w])==2*self.D:
                self.birth[w]=t;self.tracked.append(w);self.E[w]=tdirect(self.g,w);CT['center_birth']+=1
        if self.flush and self.flush.step(self):self.flush=None
        self.clock=t
        if self.clock%self.K==0:
            assert self.flush is None
            self.flush=TriFlush(self);self.base_graph=clone(self.g)
            self.base_centers=tuple(self.tracked);self.hard=[];self.touched=set()
        CT['tri_updates']+=1

class SService:
    def __init__(self,g,T):
        self.g=clone(g);self.T=T
        self.cache={u:self.direct(u) for u in range(len(g)) if len(g[u])>T}
    def direct(self,u):return sum(len(self.g[w])-1 for w in self.g[u])
    def query(self,u):
        if u in self.cache:return self.cache[u]
        assert len(self.g[u])<=self.T
        return self.direct(u)
    def check(self,u):
        assert self.query(u)==self.direct(u)
        CT['S_queries']+=1
    def update(self,u,v,s):
        for a,b in ((u,v),(v,u)):
            if a in self.cache:self.cache[a]+=s*(len(self.g[b])-1)
        adj_edit(self.g,u,v,s)
        for h in self.cache:self.cache[h]+=s*(int(u in self.g[h])+int(v in self.g[h]))
        for a in (u,v):
            if len(self.g[a])>self.T and a not in self.cache:
                self.cache[a]=self.direct(a);CT['S_promotion']+=1
            if len(self.g[a])<=self.T and a in self.cache:
                del self.cache[a];CT['S_demotion']+=1

def run_epochs():
    rng=random.Random(674730)
    for rep in range(110):
        n=rng.randrange(5,11)
        g=[set() for _ in range(n)];T=rng.randrange(1,4);D=rng.randrange(1,4);K=rng.randrange(2,7)
        # Start empty to validate many independent births.
        tri=TriService(g,T,D,K)
        common=Service(g,[1]*n,T,K)
        weighted=Service(g,[0]*n,T,K)
        ss=SService(g,rng.randrange(1,4))
        P=0;F=0;tottri=0
        for _ in range(100):
            u,v=rng.sample(range(n),2);s=-1 if v in g[u] else 1
            c=common.query(u,v);assert c==len(g[u]&g[v])
            if s==1:
                P+=tri.query(u)+tri.query(v)+(len(g[u])+len(g[v])-4)*c+weighted.query(u,v)
                F+=ss.query(u)+ss.query(v)+len(g[u])*len(g[v])
            tri.update(u,v,s,c);ss.update(u,v,s);common.update(('E',u,v,s))
            weighted.update(('E',u,v,s));weighted.update(('W',u,s));weighted.update(('W',v,s))
            adj_edit(g,u,v,s);tottri+=s*c
            if s==-1:
                P-=tri.query(u)+tri.query(v)+(len(g[u])+len(g[v])-4)*c+weighted.query(u,v)
                F-=ss.query(u)+ss.query(v)+len(g[u])*len(g[v])
            assert weighted.g==common.g==tri.g==ss.g==g
            assert P==paws(g),(P,paws(g))
            assert tottri==len(triangles(g))
            assert F-3*tottri==paths(g)
            CT['paw_path_updates']+=1
            for w in range(n):tri.check(w);ss.check(w)

def run_macro():
    rng=random.Random(928725)
    for rep in range(60):
        n=rng.randrange(5,12);g=[set() for _ in range(n)]
        pub=TriService(g,2,2,3);s_pub=SService(g,2)
        common=Service(g,[1]*n,2,3)
        for phase in range(12):
            P=2*rng.randrange(3,12);priv=TriService(g,rng.randrange(1,4),rng.randrange(1,4),rng.randrange(2,7))
            s_priv=SService(g,rng.randrange(1,4));Q=deque()
            for t in range(P):
                u,v=rng.sample(range(n),2);s=-1 if v in g[u] else 1
                c=common.query(u,v);assert c==len(g[u]&g[v]);common.update(('E',u,v,s))
                pub.update(u,v,s,c);s_pub.update(u,v,s);adj_edit(g,u,v,s)
                Q.append((u,v,s,c));assert pub.g==s_pub.g==g
                for w in range(n):pub.check(w);s_pub.check(w)
                if t>=P//2:
                    for _ in range(2):
                        a,b,d,z=Q.popleft();priv.update(a,b,d,z);s_priv.update(a,b,d)
                        for w in range(n):priv.check(w);s_priv.check(w)
            assert not Q and pub.g==priv.g==s_pub.g==s_priv.g==g
            pub=priv;s_pub=s_priv;CT['macro_switch']+=1

if __name__=='__main__':
    run_epochs();run_macro()
    for k in sorted(CT):print(k,CT[k])
    for k in ('macro_switch','new_center_rows','changed_old_rows','unchanged_old_rows','hard_event','easy_event','repeated_hard','S_promotion','S_demotion','tracked_query','untracked_query','paw_path_updates'):assert CT[k]>0
    from fractions import Fraction as F
    for x in (F('.603'),F('.589')):
        a=1-x/2;h=1-x
        p=F('1.428427')*h+F('.910804')*a if x==F('.603') else a+h+h*h/(4*a)
        assert p<2*x and a+h<=2*x and 2*h<=2*x
        print('x',x,'shape',a/h,'MM exponent',p,float(p),'budget',2*x)
    print('ALL EXACT TRIANGLE/PAW/P3 CHECKS PASSED')
