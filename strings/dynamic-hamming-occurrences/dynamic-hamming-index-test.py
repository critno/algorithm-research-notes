from random import Random
from itertools import product

DAGGER=99
def lcp(a,b):
 i=0
 while i<min(len(a),len(b)) and a[i]==b[i]:i+=1
 return i
def subst(w,x,c):
 assert 0<=x<len(w)
 return w[:x]+(c,)+w[x+1:]
class Node:
 def __init__(self,p=()):
  self.p=p;self.ch={};self.terminal=[];self.rows=[];self.heavy=None
class Path:
 def __init__(self,root,rep,nodes,variants):
  self.root=root;self.rep=rep;self.nodes=nodes;self.variants=variants;self.index=None
class Index:
 def __init__(self,rows,k):
  # row=(current word, metadata tuple, signed weight)
  self.rows=rows;self.k=k;self.root=Node();self.paths={}
  if k==0 or not rows:return
  for w,meta,wgt in rows:
   cur=self.root;cur.rows.append((w,meta,wgt))
   for c in w:
    if c not in cur.ch:cur.ch[c]=Node(cur.p+(c,))
    cur=cur.ch[c];cur.rows.append((w,meta,wgt))
   cur.terminal.append((w,meta,wgt))
  def choose(cur):
   options=[(len(cur.terminal),-1)]+[(len(v.rows),c) for c,v in cur.ch.items()]
   cur.heavy=max(options)[1]
   for v in cur.ch.values():choose(v)
  choose(self.root)
  def make(u):
   cur=u;nodes={};variants=[]
   while True:
    nodes[len(cur.p)]=cur
    c=cur.heavy if cur.heavy!=-1 else DAGGER
    for d,v in cur.ch.items():
     if d==cur.heavy:continue
     x=len(cur.p)
     for w,meta,wgt in v.rows:variants.append((subst(w,x,c),meta+(x,d),wgt))
     make(v)
    if cur.heavy==-1:break
    cur=cur.ch[cur.heavy]
   H=Path(u,cur.p,nodes,variants);self.paths[id(u)]=H
   H.index=Index(variants,k-1)
  make(self.root)
  # Original-rank filter represented as prefix predicate on the current word in metadata.
  self.same=Index([(w,meta+(w,),wgt) for w,meta,wgt in rows],k-1)
  assert sum(len(H.variants) for H in self.paths.values())<=len(rows)*(len(rows).bit_length())
 def count(self,P,filter=lambda meta:True):
  # oracle exact-prefix weighted query; production is orthogonal box.
  ans=sum(wgt for w,meta,wgt in self.rows if w[:len(P)]==P and filter(meta))
  if self.k==0 or not self.rows:return ans
  u=self.root
  while True:
   H=self.paths[id(u)];x=lcp(P,H.rep)
   ans+=H.index.count(P,lambda meta:filter(meta[:-2]) and meta[-2]<x)
   if x==len(P):break
   c=H.rep[x] if x<len(H.rep) else DAGGER
   P2=subst(P,x,c)
   if x<len(H.rep):
    prefix=P2[:x+1]
    ans+=self.same.count(P2,lambda meta:filter(meta[:-1]) and meta[-1][:len(prefix)]==prefix)
   ans+=H.index.count(P2,lambda meta:filter(meta[:-2]) and meta[-2]==x and meta[-1]!=P[x])
   v=H.nodes.get(x)
   if v is None or P[x] not in v.ch:break
   assert v.heavy!=P[x]
   u=v.ch[P[x]]
  return ans

def brute(rows,P,k,filter):
 return sum(wgt for w,meta,wgt in rows if len(w)>=len(P) and filter(meta) and sum(a!=b for a,b in zip(w,P))<=k)
def stress():
 rng=Random(9105);queries=0
 for i in range(1300):
  sig=2+i%3;rows=[]
  for j in range(rng.randrange(1,28)):
   w=tuple(rng.randrange(sig) for _ in range(rng.randrange(0,12)))
   rows.append((w,(rng.randrange(10),rng.randrange(6)),rng.randrange(-2,4)))
  # additional duplicates with different weights
  if i%3==0:rows+=rows[:3]
  k=i%4;I=Index(rows,k)
  for z in range(35):
   P=tuple(rng.randrange(sig+1) for _ in range(rng.randrange(0,12)))
   if z%3==0:
    w=rows[rng.randrange(len(rows))][0];P=w[:rng.randrange(len(w)+1)]
    if P and rng.randrange(2):P=subst(P,rng.randrange(len(P)),rng.randrange(sig+1))
   a=rng.randrange(10);b=rng.randrange(a,10);c=rng.randrange(6)
   fil=lambda meta:a<=meta[0]<=b and meta[1]<=c
   got=I.count(P,fil);expect=brute(rows,P,k,fil)
   assert got==expect,(rows,P,k,a,b,c,got,expect)
   queries+=1
 print('SIGNED PREFIX INDEX',1300,'dictionaries',queries,'queries with k=0..3 PASS',flush=True)

def frontier(t):
 # maximal completed/ready dyadic blocks covering [0,t).
 out=[];i=0
 while i<t:
  s=1
  while i%(s*2)==0 and i+4*s<=t:s*=2
  out.append((i,i+s));i+=s
 return out
def schedtest():
 tot=0;maxfront=0
 for t in range(1,50000):
  F=frontier(t);assert F[0][0]==0 and F[-1][1]==t
  count={}
  for a,b in F:
   s=b-a
   assert s==1 or a+2*s<=t
   assert a%s==0 and s&(s-1)==0
   count[s]=count.get(s,0)+1
  assert all(v<=4 for v in count.values())
  maxfront=max(maxfront,len(F));tot+=len(F)
 print('DYADIC SCHEDULE',49999,'prefixes',tot,'frontier blocks; max',maxfront,'PASS')
if __name__=='__main__':
 stress();schedtest()
