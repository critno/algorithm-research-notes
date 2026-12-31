"""Exact logical port service test, with independent atomic toggles and real row jobs.
Uses copied snapshots and direct integer dictionaries, not a worst-case benchmark.
"""
from itertools import product,combinations
from collections import Counter,deque
from math import ceil,comb
import random
S=Counter()
def clone(A):return [set(r) for r in A]
def edges(A):return [(a,b) for a in range(len(A)) for b in A[a] if a<b]
def ap(A,p,q,s):
    assert p!=q and (q in A[p])==(s<0)
    if s>0:A[p].add(q)
    else:A[p].remove(q)
def real_edit(A,p,q,s):ap(A,p,q,s);ap(A,q,p,s)
def ku(a,b):return tuple(sorted((a,b)))
def add(C,k,d):
    C[k]+=d
    if C[k]==0:del C[k]
def c_direct(A,u,v):return len(A[u]&A[v])
def q_direct(A,u,v):return sum(len(A[u]&A[w]) for w in A[u]&A[v])
def diamonds(A):return sum(comb(len(A[u]&A[v]),2) for u,v in edges(A))
def diamond_sets(A):
    RET=[]
    for u,v in edges(A):
        for w,z in combinations(A[u]&A[v],2):
            RET.append({ku(u,v),ku(u,w),ku(v,w),ku(u,z),ku(v,z)})
    return RET

def build_light(L,B):
    T=Counter();V=Counter();R=Counter()
    for w,N in enumerate(L):
        for a,b,c in product(N,repeat=3):
            T[a,b,c]+=1
            if w in B[c]:V[a,b,c]+=1
        for z in N:
            if w not in L[z]:continue
            for a,b in product(N,repeat=2):
                if a in L[z]:R[a,b]+=1
    return T,V,R

class Job:
    def __init__(self,F,i):
        self.A=clone(F.A);self.B=clone(F.B);self.i=i
        self.earlier=tuple(F.labels);self.count=0;self.ptr=0
        self.budget=ceil(len(self.earlier)/F.D)
    def step(self,F):
        for _ in range(min(self.budget,len(self.earlier)-self.ptr)):
            j=self.earlier[self.ptr];i=self.i;self.ptr+=1
            F.C0[ku(i,j)]=len(self.A[i]&self.A[j])
            F.J0[i,j]=len(self.A[i]&self.B[j])
            F.J0[j,i]=len(self.A[j]&self.B[i])
        self.count+=1
        if self.count==F.D:
            assert self.ptr==len(self.earlier)
            if any(F.id[j]>F.id[self.i] for j in F.active):S['activation_inversion']+=1
            F.active.add(self.i);S['activation']+=1
            return True
        return False

class Service:
    def __init__(self,A,D,atom_check=False):
        self.A=clone(A);self.D=D;self.P=3*D;self.atom_check=atom_check
        self.L=[set(sorted(r)[:self.P]) for r in A];self.B=[set(r)-ell for r,ell in zip(A,self.L)]
        self.labels=[u for u in range(len(A)) if len(A[u])>D]
        self.id={u:i for i,u in enumerate(self.labels)};self.active=set(self.labels);self.pending={}
        self.C0={ku(u,v):len(A[u]&A[v]) for u in self.labels for v in self.labels}
        self.J0={(u,v):len(A[u]&self.B[v]) for u in self.labels for v in self.labels}
        self.Cd=Counter();self.Jd=Counter()
        self.T,self.V,self.R=build_light(self.L,self.B)
        self.check_aux()
    def check_aux(self):
        assert (self.T,self.V,self.R)==build_light(self.L,self.B)
        for u in self.active:
            for v in self.active:
                assert self.C0[ku(u,v)]+self.Cd[ku(u,v)]==len(self.A[u]&self.A[v])
                assert self.J0[u,v]+self.Jd[u,v]==len(self.A[u]&self.B[v])
        S['auxiliary_checks']+=1
    def c(self,u,v):
        if u in self.active and v in self.active:return self.C0[ku(u,v)]+self.Cd[ku(u,v)]
        a=u if u not in self.active else v
        assert len(self.A[a])<=self.P
        return c_direct(self.A,u,v)
    def j(self,u,w):
        assert u in self.active and w in self.active
        return self.J0[u,w]+self.Jd[u,w]
    def q(self,u,v):
        R=self.R[u,v];I=0;II=0
        if u in self.active:
            S['caseI_active_query']+=1
            for w in self.active:
                if u not in self.A[w] or v not in self.A[w]:continue
                if u in self.B[w] or v in self.B[w]:
                    c=self.c(u,w);I+=c;S['dirty_w_outer']+=int(c>0)
                else:
                    c=self.j(u,w);I+=c;S['dirty_w_internal']+=int(c>0)
        else:
            S['caseI_scan_query']+=1
            assert len(self.A[u])<=self.P
            for w in self.A[u]&self.A[v]:
                if u in self.B[w] or v in self.B[w]:
                    c=len(self.A[u]&self.A[w]);I+=c;S['dirty_w_outer_scan']+=int(c>0)
                else:
                    c=len(self.A[u]&self.B[w]);I+=c;S['dirty_w_internal_scan']+=int(c>0)
        for z in self.active:
            if u in self.B[z]:
                c=self.T[u,v,z];II+=c;S['dirty_z_outer']+=int(c>0)
            elif u in self.L[z]:
                c=self.V[u,v,z];II+=c;S['dirty_z_internal']+=int(c>0)
        S['all_light_nonzero']+=int(R>0)
        # Independently classify each actual witness.
        truth=[0,0,0]
        for w in self.A[u]&self.A[v]:
            for z in self.A[w]&self.A[u]:
                if any(t in self.B[w] for t in (u,v,z)):truth[0]+=1
                elif u in self.B[z] or w in self.B[z]:truth[1]+=1
                else:truth[2]+=1
        assert [I,II,R]==truth,(u,v,[I,II,R],truth)
        return I+II+R
    def check(self,u,v):
        q=self.q(u,v);assert q==q_direct(self.A,u,v)
        assert self.c(u,v)==c_direct(self.A,u,v)
        if v in self.A[u]:
            c=self.c(u,v)
            assert comb(c,2)+q+self.q(v,u)-2*c==sum(ku(u,v) in E for E in diamond_sets(self.A))
            S['edge_local_queries']+=1
        S['queries']+=1
    def toggleA(self,p,q,s):
        if p in self.id:
            for j in self.labels:
                if j==p:add(self.Cd,ku(p,p),s)
                else:add(self.Cd,ku(p,j),s*int(q in self.A[j]))
                add(self.Jd,(p,j),s*int(q in self.B[j]))
        ap(self.A,p,q,s)
        if self.atom_check:self.check_aux()
    def toggleB(self,p,q,s):
        if p in self.id:
            for j in self.labels:add(self.Jd,(j,p),s*int(q in self.A[j]))
        if p in self.L[q]:
            for a,b in product(self.L[q],repeat=2):add(self.V,(a,b,p),s)
            S['opposite_heavy_toggle']+=1
        ap(self.B,p,q,s)
        if self.atom_check:self.check_aux()
    def toggleL(self,p,q,s):
        LP=self.L[p]|{q}
        row=lambda w: LP if w==p else self.L[w]
        triples=[]
        for a,b in product(LP,repeat=2):
            triples.extend([(q,a,b),(a,q,b),(a,b,q)])
        ts=set(triples);S['duplicate_triples']+=len(triples)-len(ts)
        quad=[]
        for a,b in product(LP,repeat=2):
            quad.extend([(q,a,p,b),(a,q,p,b),(a,b,p,q)])
        quad.extend((a,b,q,p) for a in LP for b in row(q))
        quad.extend((q,b,w,p) for w in LP for b in row(w))
        qs=set(quad);S['duplicate_quads']+=len(quad)-len(qs)
        def tv(a,b,c):return int(a in self.L[p] and b in self.L[p] and c in self.L[p])
        def rv(a,b,w,z):
            return int(a in self.L[w] and b in self.L[w] and z in self.L[w] and w in self.L[z] and a in self.L[z])
        tb={abc:tv(*abc) for abc in ts};rb={ab:rv(*ab) for ab in qs}
        ap(self.L,p,q,s)
        for a,b,c in ts:
            dif=tv(a,b,c)-tb[a,b,c]
            add(self.T,(a,b,c),dif)
            if p in self.B[c]:add(self.V,(a,b,c),dif)
        for a,b,w,z in qs:add(self.R,(a,b),rv(a,b,w,z)-rb[a,b,w,z])
        if self.atom_check:self.check_aux()
    def update(self,u,v,s):
        assert (v in self.A[u])==(s<0)
        if s>0:
            self.toggleA(u,v,s);self.toggleA(v,u,s)
            for a,b in ((u,v),(v,u)):
                (self.toggleL if len(self.L[a])<self.P else self.toggleB)(a,b,s)
        else:
            for a,b in ((u,v),(v,u)):
                if b in self.L[a]:
                    self.toggleL(a,b,s)
                    if self.B[a]:
                        z=min(self.B[a]);self.toggleB(a,z,-1);self.toggleL(a,z,1)
                        S['port_promotion']+=1
                else:self.toggleB(a,b,s)
            self.toggleA(u,v,s);self.toggleA(v,u,s)
        # Same graph-prefix snapshot for all births; existing owner jobs first.
        for a in sorted((u,v)):
            if a in self.pending and self.pending[a].step(self):del self.pending[a]
            if a not in self.id and len(self.A[a])==2*self.D:
                self.id[a]=len(self.labels);self.labels.append(a)
                self.pending[a]=Job(self,a);S['births']+=1
        for a in (u,v):
            assert self.A[a]==self.L[a]|self.B[a] and not self.L[a]&self.B[a]
            assert len(self.L[a])==min(self.P,len(self.A[a]))
            assert a in self.active or len(self.A[a])<=self.P
        S['updates']+=1;S['insert' if s>0 else 'delete']+=1
        self.check_aux()
    def delta(self,u,v):
        assert v not in self.A[u]
        c=self.c(u,v);return comb(c,2)+self.q(u,v)+self.q(v,u)

def run_epochs():
    rng=random.Random(7749)
    for rep in range(70):
        n=rng.randrange(5,11);D=rng.choice([1,1,1,2,3])
        g=[set() for _ in range(n)]
        for a,b in combinations(range(n),2):
            if rng.random()<.15:real_edit(g,a,b,1)
        F=Service(g,D,atom_check=rep<10)
        count=diamonds(g);seen=set()
        for _ in range(65):
            u,v=rng.sample(range(n),2);s=-1 if v in F.A[u] else 1
            if s>0:count+=F.delta(u,v)
            F.update(u,v,s)
            if s<0:count-=F.delta(u,v)
            assert count==diamonds(F.A)
            if ku(u,v) in seen:S['repeated_edge']+=1
            seen.add(ku(u,v))
            for _ in range(4):F.check(*rng.sample(range(n),2))
def run_macro():
    rng=random.Random(9618)
    for rep in range(50):
        n=rng.randrange(5,12);G=[set() for _ in range(n)]
        pub=Service(G,1);count=0
        for phase in range(10):
            length=2*rng.randrange(2,8)
            priv=Service(G,rng.choice([1,1,2,3]));queue=deque()
            for t in range(length):
                u,v=rng.sample(range(n),2);s=-1 if v in G[u] else 1
                if s>0:count+=pub.delta(u,v)
                pub.update(u,v,s)
                if s<0:count-=pub.delta(u,v)
                real_edit(G,u,v,s);queue.append((u,v,s))
                assert pub.A==G and count==diamonds(G)
                for _ in range(2):pub.check(*rng.sample(range(n),2))
                if t>=length//2:
                    for _ in range(2):
                        priv.update(*queue.popleft());priv.check(*rng.sample(range(n),2))
            assert not queue and priv.A==pub.A==G
            pub=priv;S['macro_switches']+=1
            for u,v in combinations(range(n),2):pub.check(u,v)

if __name__=='__main__':
    run_epochs();run_macro()
    for k,v in sorted(S.items()):print(k,v)
    for k in ('dirty_w_outer','dirty_w_internal','dirty_z_outer','dirty_z_internal','dirty_w_outer_scan','dirty_w_internal_scan','all_light_nonzero','port_promotion','births','activation','duplicate_triples','duplicate_quads','repeated_edge','macro_switches','edge_local_queries'):
        assert S[k]>0,k
    print('ALL EXACT DIAMOND PORT CHECKS PASSED')
