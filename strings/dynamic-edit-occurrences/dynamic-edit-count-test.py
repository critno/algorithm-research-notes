from random import Random
from itertools import product, combinations
from functools import lru_cache
DAGGER=7
SUBSETS=[tuple(i for i in range(3) if mask>>i&1) for mask in range(1,8)]

def lcp(a,b):
 i=0
 while i<min(len(a),len(b)) and a[i]==b[i]:i+=1
 return i

@lru_cache(None)
def prefed(P,W):
 # edit distance to a prefix; independently compute full DP row and min
 prev=list(range(len(W)+1))
 for i,a in enumerate(P,1):
  cur=[i]
  for j,b in enumerate(W,1):
   cur.append(min(prev[j]+1,cur[-1]+1,prev[j-1]+(a!=b)))
  prev=cur
 return min(prev)

def sub(W,x,c):return W[:x]+(c,)+W[x+1:]
def delete(W,x):return W[:x]+W[x+1:]
def insert(W,x,c):return W[:x]+(c,)+W[x:]

class Node:
 def __init__(self,p=()):
  self.p=p;self.ch={};self.term=[];self.rows=[];self.h=None
def paths(rows):
 root=Node()
 for row in rows:
  W=row[0][0];u=root;u.rows.append(row)
  for c in W:
   if c not in u.ch:u.ch[c]=Node(u.p+(c,))
   u=u.ch[c];u.rows.append(row)
  u.term.append(row)
 def choose(u):
  u.h=max([(len(u.term),-1)]+[(len(v.rows),c) for c,v in u.ch.items()])[1]
  for v in u.ch.values():choose(v)
 choose(root);return root
def path(u):
 nodes={};exits=[];a=u
 while True:
  x=len(a.p);nodes[x]=a;c=DAGGER if a.h==-1 else a.h
  for d,v in a.ch.items():
   if d!=a.h:
    for row in v.rows:exits.append((x,d,c,row))
  if a.h==-1:return a.p,nodes,exits
  a=a.ch[a.h]

def count(rows,queries):
 if not rows:return 0
 if not queries:return sum(weight for _,weight in rows)
 P,k=queries[0];others=queries[1:];m=len(P)
 # Exact-prefix class, plus shorter-key prefix class
 discharged=[]
 for ws,weight in rows:
  W=ws[0]
  if W[:m]==P or len(W)<m and P[:len(W)]==W and m-len(W)<=k:
   discharged.append((ws[1:],weight))
 ans=count(discharged,others)
 if k==0 or m==0:return ans
 root=paths(rows);u=root
 def ie(transformrows,ps):
  total=0
  for B in SUBSETS:
   R=[(tuple(trans[i] for i in B)+tail,weight) for trans,tail,weight in transformrows]
   Q=tuple((ps[i],k-1) for i in B)+others
   total+=(1 if len(B)%2 else -1)*count(R,Q)
  return total
 while True:
  W,nodes,exits=path(u);x=lcp(P,W)
  earlier=[]
  for y,d,c,(ws,weight) in exits:
   if y<x:
    S=ws[0]
    earlier.append(((sub(S,y,c),delete(S,y),insert(S,y,c)),ws[1:],weight))
  ans+=ie(earlier,(P,P,P))
  if x==m:break
  c=W[x] if x<len(W) else DAGGER;Pc=sub(P,x,c);Pd=delete(P,x)
  # heavy continuation strictly through x and exact prefix enforced
  if x<len(W):
   prefix=Pc[:x+1]
   H=[((ws[0],ws[0],ws[0]),ws[1:],weight) for ws,weight in rows if ws[0][:len(prefix)]==prefix]
   ans+=ie(H,(Pc,insert(P,x,c),Pd))
  # all light siblings at the divergence, except exact query child
  sib=[]
  for y,d,c0,(ws,weight) in exits:
   if y==x and d!=P[x]:
    assert c0==c
    S=ws[0]
    sib.append(((sub(S,x,c),delete(S,x),S),ws[1:],weight))
  ans+=ie(sib,(Pc,P,Pd))
  v=nodes.get(x)
  if v is None or P[x] not in v.ch:break
  assert v.h!=P[x]
  u=v.ch[P[x]]
 return ans

def brute(rows,Q):
 return sum(weight for ws,weight in rows if all(prefed(P,W)<=b for W,(P,b) in zip(ws,Q)))
def tests():
 # validate greedy prefix identity and substitutions/insertions/deletions
 seq=[w for n in range(6) for w in product(range(2),repeat=n)]
 cases=0
 for P in seq:
  for W in seq:
   x=lcp(P,W)
   assert prefed(P,W)==prefed(P[x:],W[x:])
   if x<min(len(P),len(W)):
    a=P[x:];b=W[x:]
    assert prefed(a,b)==1+min(prefed(a[1:],b[1:]),prefed(a,b[1:]),prefed(a[1:],b))
   cases+=1
 print('GREEDY PREFIX',cases,'pairs PASS',flush=True)
 rng=Random(87413);qcases=0
 for i in range(500):
  sig=2+i%3;h=1 if i%3 else 2
  R=[]
  for j in range(rng.randrange(1,15)):
   ws=tuple(tuple(rng.randrange(sig) for _ in range(rng.randrange(0,9))) for _ in range(h));R.append((ws,rng.randrange(-2,4)))
  if i%4==0:R+=R[:2]
  for z in range(14):
   Q=[]
   for j in range(h):
    if z%3==0:
     P=R[rng.randrange(len(R))][0][j]
     P=P[:rng.randrange(len(P)+1)]
     if P and rng.randrange(2):P=sub(P,rng.randrange(len(P)),rng.randrange(sig+1))
    else:P=tuple(rng.randrange(sig+1) for _ in range(rng.randrange(0,9)))
    b=rng.randrange(0,3) if h==1 else rng.randrange(0,2)
    Q.append((P,b))
   Q=tuple(Q);got=count(R,Q);exp=brute(R,Q)
   assert got==exp,(R,Q,got,exp)
   qcases+=1
 print('TUPLE INTERSECTION',500,'signed dictionaries',qcases,'queries k<=2 PASS',flush=True)
 qcases=0
 for i in range(150):
  R=[((tuple(rng.randrange(3) for _ in range(rng.randrange(1,10))),),1) for j in range(1+rng.randrange(9))]
  P=tuple(rng.randrange(3) for _ in range(1+rng.randrange(11)));Q=((P,3),)
  got=count(R,Q);exp=brute(R,Q)
  assert got==exp,(R,Q,got,exp)
  qcases+=1
 print('DEEP RECURSION',qcases,'k=3 queries PASS',flush=True)
if __name__=='__main__':tests()
