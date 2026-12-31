"""Exact tests of weighted birth-baseline + future-only corrections + chunk/macro cutovers.
Logical copied immutable snapshots and schoolbook products replace asymptotic kernels.
"""
from itertools import combinations_with_replacement,combinations
from collections import Counter,deque
from math import ceil
import random

ST=Counter()
def key(a,b):return (a,b) if a<=b else (b,a)
def clone(g):return [set(x) for x in g]
def adj_edit(g,u,v,s):
    assert u!=v and ((v in g[u])==(s==-1))
    if s==1:g[u].add(v);g[v].add(u)
    else:g[u].remove(v);g[v].remove(u)
def direct(g,W,p,q):return sum(W[w] for w in g[p]&g[q])
def apply(g,W,op):
    if op[0]=='E':adj_edit(g,*op[1:])
    else:W[op[1]]+=op[2]

class Birth:
    def __init__(self,S,u):
        self.row=u;self.g=clone(S.g);self.W=list(S.W)
        self.earlier=tuple(S.labels);self.todo=iter(self.earlier)
        self.count=0;self.done=0
        self.budget=ceil(len(self.earlier)/S.T)
    def step(self,S):
        for i in range(min(self.budget,len(self.earlier)-self.done)):
            v=next(self.todo)
            S.base[key(self.row,v)]=direct(self.g,self.W,self.row,v)
            self.done+=1
        self.count+=1
        if self.count==S.T:
            assert self.done==len(self.earlier)
            if any(S.ids[w]>S.ids[self.row] for w in S.active):ST['activation_inversion']+=1
            S.active.add(self.row);ST['activations']+=1
            return True
        return False

class Flush:
    def __init__(self,S):
        self.events=S.curcols
        self.labels=tuple(S.labels)
        self.keys=list(combinations_with_replacement(self.labels,2))
        self.new={};self.old=S.B;self.i=0;self.steps=0
        self.budget=ceil(len(self.keys)/S.K)
    def step(self,S):
        for _ in range(min(self.budget,len(self.keys)-self.i)):
            a,b=self.keys[self.i];k=key(a,b)
            self.new[k]=self.old.get(k,0)+sum(d for bits,d in self.events if a in bits and b in bits)
            self.i+=1
        self.steps+=1
        if self.steps==S.K:
            assert self.i==len(self.keys)
            S.B=self.new;ST['chunk_commits']+=1
            return True
        return False

class Service:
    def __init__(self,g,W,T,K):
        self.g=clone(g);self.W=list(W);self.T=T;self.K=K
        self.labels=[v for v in range(len(g)) if len(g[v])>T]
        self.ids={v:i for i,v in enumerate(self.labels)}
        self.active=set(self.labels);self.pending={}
        self.base={key(a,b):direct(g,W,a,b) for a,b in combinations_with_replacement(self.labels,2)}
        self.E={k:0 for k in self.base};self.B={}
        self.curcols=[];self.flush=None;self.clock=0;self.birth={v:0 for v in self.labels}
        self.born_after_cols=0
    def query(self,a,b):
        if a not in self.active or b not in self.active:
            c=a if a not in self.active else b
            assert len(self.g[c])<=3*self.T
            ST['scan_queries']+=1
            return direct(self.g,self.W,a,b)
        k=key(a,b)
        assert k in self.base and k in self.E
        ans=self.base[k]+self.E[k]+self.B.get(k,0)
        for bits,d in self.curcols+([] if self.flush is None else self.flush.events):
            if a in bits and b in bits:ans+=d
        ST['cached_queries']+=1
        if self.birth[a]!=self.birth[b]:ST['different_birth_queries']+=1
        if a==b:ST['diagonal_cached_queries']+=1
        return ans
    def check(self,a,b):
        got=self.query(a,b);want=direct(self.g,self.W,a,b)
        assert got==want,(got,want,a,b,self.g,self.W,self.labels,self.active,self.base,self.E,self.B,self.curcols,self.flush.events if self.flush else [])
        ST['queries']+=1
        if a==b:ST['diagonal_queries']+=1
    def admit(self,u):
        assert u not in self.ids and len(self.g[u])==2*self.T
        self.ids[u]=len(self.labels);self.labels.append(u);self.birth[u]=self.clock+1
        for v in self.labels:self.E[key(u,v)]=0
        if self.curcols or (self.flush and self.flush.events):ST['birth_with_old_weight_columns']+=1
        self.pending[u]=Birth(self,u);ST['births']+=1
    def update(self,op):
        if op[0]=='E':
            _,u,v,s=op
            for a,b in ((u,v),(v,u)):
                if a in self.ids:
                    for j in self.labels:
                        if j!=a:self.E[key(a,j)]+=s*self.W[b]*int(b in self.g[j])
                    self.E[key(a,a)]+=s*self.W[b]
            adj_edit(self.g,u,v,s)
            for a in sorted((u,v)):
                if a in self.pending and self.pending[a].step(self):del self.pending[a]
                if a not in self.ids and len(self.g[a])==2*self.T:self.admit(a)
            ST['insert' if s==1 else 'delete']+=1
        else:
            _,w,d=op
            bits={v for v in self.labels if w in self.g[v]}
            self.curcols.append((bits,d))
            self.W[w]+=d;ST['positive_weight' if d>0 else 'negative_weight']+=1
        if self.flush and self.flush.step(self):self.flush=None
        self.clock+=1
        if self.clock%self.K==0:
            assert self.flush is None
            self.flush=Flush(self);self.curcols=[]
        ST['updates']+=1

def randomop(rng,g):
    n=len(g)
    if rng.random()<.5:
        a,b=rng.sample(range(n),2);return ('E',a,b,-1 if b in g[a] else 1)
    else:return ('W',rng.randrange(n),rng.choice([-8,-3,-1,1,2,7]))

def run_epochs():
    rng=random.Random(562990)
    for rep in range(180):
        n=rng.randrange(5,13);W=[rng.randrange(-5,6) for _ in range(n)]
        g=[set() for _ in range(n)]
        for a,b in combinations(range(n),2):
            if rng.random()<.2:adj_edit(g,a,b,1)
        S=Service(g,W,rng.randrange(1,4),rng.randrange(2,7))
        for i in range(120):
            S.update(randomop(rng,S.g))
            for _ in range(5):S.check(rng.randrange(n),rng.randrange(n))
    # Two born later, one waits while the later one activates, plus weight
    # changes before/after each birth and across multiple chunk commits.
    S=Service([set() for _ in range(10)],[1]*10,1,3)
    ops=[('W',4,3),('E',0,2,1),('E',0,3,1),('W',2,-2),('E',1,4,1),('E',1,5,1),('W',3,7),('E',1,6,1),('W',2,-9),('W',4,5),('E',0,4,1)]
    for op in ops:
        S.update(op)
        for a,b in combinations_with_replacement(range(10),2):S.check(a,b)
    assert 0 in S.active and 1 in S.active and S.ids[0]<S.ids[1]

def run_macros():
    rng=random.Random(80941)
    for rep in range(70):
        n=rng.randrange(5,12);g=[set() for _ in range(n)];W=[0]*n
        pub=Service(g,W,2,3)
        for phase in range(12):
            P=2*rng.randrange(3,13)
            priv=Service(g,W,rng.randrange(1,4),rng.randrange(2,7));Q=deque()
            for t in range(P):
                op=randomop(rng,g);pub.update(op);apply(g,W,op);Q.append(op)
                assert pub.g==g and pub.W==W
                for _ in range(4):pub.check(rng.randrange(n),rng.randrange(n))
                if t>=P//2:
                    for _ in range(2):
                        priv.update(Q.popleft())
                        for i in range(2):priv.check(rng.randrange(n),rng.randrange(n))
            assert not Q and priv.g==g==pub.g and priv.W==W==pub.W
            pub=priv;ST['macro_switches']+=1
            for a,b in combinations_with_replacement(range(n),2):pub.check(a,b)

if __name__=='__main__':
    run_epochs();run_macros()
    for k in sorted(ST):print(k,ST[k])
    for k in ('activation_inversion','birth_with_old_weight_columns','different_birth_queries','diagonal_cached_queries','macro_switches','chunk_commits','negative_weight','delete'):
        assert ST[k]>0
    from fractions import Fraction as F
    A,B,x=F('1.524751'),F('.846588'),F('.570')
    assert 1<=x/(1-x)<=F('1.5')
    e=A*(1-x)+B*x
    assert e<2*x
    print('MM exponent',str(e),float(e),'budget',float(2*x),'limit',float(A/(2+A-B)))
    print('ALL EXACT WEIGHTED INTERSECTION CHECKS PASSED')
