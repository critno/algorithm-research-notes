from random import Random
from collections import Counter
from math import log
class Tree:
 def __init__(self):
  self.parent={0:None};self.children={0:[]};self.depth={0:0};self.size={0:0};self.heavy={0:None};self.pid={0:0};self.bid={};self.next=1;self.npath=1;self.nbranch=0;self.leaves=[];self.lightcnt=Counter();self.stats=Counter()
 def node(self,p,d):
  v=self.next;self.next+=1;self.parent[v]=p;self.children[v]=[];self.depth[v]=d;self.size[v]=0;self.heavy[v]=None;return v
 def path(self):
  j=self.npath;self.npath+=1;return j
 def edge(self,p,v,bid=None):
  if bid is None:bid=self.nbranch;self.nbranch+=1
  self.bid[p,v]=bid;return bid
 def memberships(self,v):
  R={}
  while v is not None:
   R.setdefault(self.pid[v],self.depth[v]);v=self.parent[v]
  return R
 def ancestry(self,x):
  A=[]
  while self.parent[x] is not None:
   v=self.parent[x];A.append((v,x));x=v
  return A
 def under(self,v):
  return [x for x in self.leaves if any(a==v for a,b in self.ancestry(x)) or x==v]
 def assign_chain(self,v,pid):
  while v is not None:self.pid[v]=pid;v=self.heavy[v]
 def check(self):
  for v in self.children:
   if self.children[v]:
    assert self.size[v]==sum(self.size[c] for c in self.children[v])
    h=self.heavy[v];assert h in self.children[v]
    for c in self.children[v]:
     if c!=h:assert 3*self.size[c]<=2*self.size[v]
     assert (self.pid[v]==self.pid[c])==(c==h)
  if self.leaves:
   for z in self.leaves:
    assert len(self.memberships(z))<=2+int(log(len(self.leaves),1.5))
 def incr(self,v):
  while v is not None:self.size[v]+=1;v=self.parent[v]
 def insert(self,rng):
  old={x:self.memberships(x) for x in self.leaves}
  edges=[(p,v) for p,C in self.children.items() for v in C if self.depth[v]>self.depth[p]+1]
  if edges and rng.randrange(3)==0:
   p,b=rng.choice(edges);d=rng.randrange(self.depth[p]+1,self.depth[b]);v=self.node(p,d)
   self.children[p][self.children[p].index(b)]=v;self.parent[b]=v
   branch=self.bid.pop((p,b));self.edge(p,v,branch)
   self.children[v].append(b);self.edge(v,b)
   self.size[v]=self.size[b];self.heavy[v]=b;self.pid[v]=self.pid[b]
   if self.heavy[p]==b:self.heavy[p]=v
   self.stats['edge_splits']+=1
  else:
   v=rng.choice([x for x in self.children if self.children[x] or x==0])
  z=self.node(v,self.depth[v]+rng.randrange(1,100));self.size[z]=0;self.children[v].append(z);self.edge(v,z);self.leaves.append(z);self.pid[z]=self.path()
  if self.heavy[v] is None:
   self.heavy[v]=z;self.pid[z]=self.pid[v]
  self.incr(z)
  assert all(self.memberships(x)==R for x,R in old.items())
  L=[(a,b) for a,b in self.ancestry(z) if self.heavy[a]!=b]
  self.stats['insertions']+=1;self.stats['light_visits']+=len(L)
  for a,b in L:self.lightcnt[a,self.bid[a,b]]+=1
  for v,b in L:
   if 3*self.size[b]<=2*self.size[v]:continue
   a=self.heavy[v];s=self.size[v]
   q=self.lightcnt[v,self.bid[v,b]]
   assert 6*q>=s,(s,q,v,b)
   self.stats['charges']+=q
   for child in self.children[v]:self.lightcnt[v,self.bid[v,child]]=0
   A=self.under(a);B=self.under(b);pre={x:self.memberships(x) for x in self.leaves}
   H=self.pid[v];Bp=self.pid[b];Ap=self.path()
   self.heavy[v]=b;self.assign_chain(a,Ap);self.assign_chain(b,H)
   self.stats['switches']+=1;self.stats['switched_mass']+=len(A)+len(B)
   for z0 in self.leaves:
    cur=self.memberships(z0);o=pre[z0];diff={p for p in cur.keys()|o.keys() if cur.get(p)!=o.get(p)}
    if z0 in A:assert diff<={H,Ap}
    elif z0 in B:assert diff<={H,Bp}
    else:assert not diff
    self.stats['membership_changes']+=len(diff)
  self.check()
  assert self.stats['charges']<=self.stats['light_visits']
  assert self.stats['switched_mass']<=6*self.stats['charges']
  return z
def lca_depth(T,a,b):
 seen={a};u=a
 while T.parent[u] is not None:u=T.parent[u];seen.add(u)
 u=b
 while u not in seen:u=T.parent[u]
 return T.depth[u]
def score(T,a,b):
 A=T.memberships(a);B=T.memberships(b)
 return max(min(A[h],B[h]) for h in A.keys()&B.keys())
rng=Random(193);out=Counter();checks=0
for i in range(60):
 T=Tree()
 for j in range(100+i%60):
  z=T.insert(rng)
  for _ in range(10):
   a,b=rng.choices(T.leaves,k=2);assert score(T,a,b)==lca_depth(T,a,b);checks+=1
 out.update(T.stats)
print('HYSTERETIC SWITCHES',dict(out),'LCA min-coordinate tests',checks,'PASS')
