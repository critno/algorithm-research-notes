from itertools import product
from random import Random
from collections import defaultdict

def brute_cov(S,P,L=0,R=None):
 if R is None:R=len(S)
 if L==R:return True
 if not P:return False
 return all(any(S[i:i+len(P)]==P and i<=p<i+len(P) for i in range(0,len(S)-len(P)+1)) for p in range(L,R))

def packages(X,L,R,q):
 # Oracle construction: enumerate local substrings, then compress by equality of occurrence sets.
 # Same sets correspond to a single suffix-tree edge or unary-path spelling.
 D=defaultdict(list)
 for d in range(1,min(q,len(X))+1):
  for w in {X[i:i+d] for i in range(len(X)-d+1)}:
   pos=tuple(i for i in range(len(X)-d+1) if X[i:i+d]==w)
   D[pos].append(w)
 out=[]
 for pos,words in D.items():
  words.sort(key=len); W=words[-1];a=len(words[0]);b=len(W)
  assert len(words)==b-a+1 and all(w==W[:len(w)] for w in words)
  left=[p for p in pos if p<=L];right=[p for p in pos if p<R]
  if not left or not right:continue
  lo=left[-1];hi=right[-1]
  mids=[p for p in pos if lo<=p<=hi]
  threshold=max([R-hi]+[v-u for u,v in zip(mids,mids[1:])])
  aa=max(a,threshold)
  if aa<=b:out.append((W,aa,b))
 return tuple(out)

def membership(P,packs):
 return sum(a<=len(P)<=b and W[:len(P)]==P for W,a,b in packs)

class Scale:
 def __init__(self,s,q):
  self.q=q;self.nid=0;self.blocks=[]
  for i in range(0,len(s),q):
   self.blocks.append([self.newid(),list(s[i:i+q])])
  if len(self.blocks)>1 and len(self.blocks[-1][1])<q:
   _,B=self.blocks.pop();self.blocks[-1][1].extend(B)
  self.packs={};self.changed=0
  self.rebuild(set(b[0] for b in self.blocks))
 def newid(self):
  self.nid+=1;return self.nid
 def text(self):return tuple(c for _,B in self.blocks for c in B)
 def local(self,i):
  s=self.text();L=sum(len(B) for _,B in self.blocks[:i]);R=L+len(self.blocks[i][1]);u=max(0,L-self.q);v=min(len(s),R+self.q)
  return s[u:v],L-u,R-u
 def rebuild(self,ids):
  for i,(k,B) in enumerate(self.blocks):
   if k in ids:
    X,L,R=self.local(i);self.packs[k]=packages(X,L,R,self.q);self.changed+=1
 def update(self,op,p,c=None):
  q=self.q;s=self.text()
  oldloc={key:self.local(i) for i,(key,B) in enumerate(self.blocks)}
  # identify edited core, including insertion at end
  ix=0;offset=p
  while ix<len(self.blocks)-1 and offset>=len(self.blocks[ix][1]):offset-=len(self.blocks[ix][1]);ix+=1
  if not self.blocks:
   assert op==0;self.blocks=[[self.newid(),[c]]];self.rebuild({self.blocks[0][0]});return
  old_dirty={key for key,B in self.blocks[max(0,ix-3):ix+4]}
  if op==0:self.blocks[ix][1].insert(offset,c)
  elif op==1:self.blocks[ix][1].pop(offset)
  else:self.blocks[ix][1][offset]=c
  if len(self.blocks[ix][1])>2*q:
   B=self.blocks[ix][1];self.blocks[ix][1]=B[:q];self.blocks.insert(ix+1,[self.newid(),B[q:]])
  elif len(self.blocks[ix][1])<q and len(self.blocks)>1:
   j=ix+1 if ix+1<len(self.blocks) else ix-1
   a,b=sorted([ix,j]);self.blocks[a][1].extend(self.blocks[b][1]);self.blocks.pop(b);ix=a
   if len(self.blocks[ix][1])>2*q:
    B=self.blocks[ix][1];k=len(B)//2;self.blocks[ix][1]=B[:k];self.blocks.insert(ix+1,[self.newid(),B[k:]])
  elif len(self.blocks[ix][1])==0:
   self.blocks.pop(ix)
  new_dirty={key for key,B in self.blocks[max(0,ix-3):ix+5]}
  dirty=old_dirty|new_dirty
  assert len(dirty)<=12
  for key in dirty:self.packs.pop(key,None)
  for i,(key,B) in enumerate(self.blocks):
   if key not in dirty:assert oldloc[key]==self.local(i)
  self.rebuild(dirty)
  assert set(self.packs)=={key for key,B in self.blocks}
  assert len(self.blocks)<=1 or all(q<=len(B)<=2*q for _,B in self.blocks)
  expected=s[:p]+((c,) if op!=1 else ())+s[p+(op!=0):]
  assert self.text()==expected
 def query(self,P,L,R):
  s=self.text();assert self.q//2<len(P)<=self.q or self.q==1
  A=0;interior=[];covered=False
  for i,(key,B) in enumerate(self.blocks):
   lo=A;hi=A+len(B);A=hi
   u=max(0,lo-self.q);v=min(len(s),hi+self.q)
   if L<=u and v<=R:
    assert L<=lo<hi<=R
    interior.append((lo,hi,key))
  passed=sum(membership(P,self.packs[key]) for lo,hi,key in interior)
  if passed!=len(interior):return False
  if interior:
   assert all(x[1]==y[0] for x,y in zip(interior,interior[1:]))
   intervals=[(L,interior[0][0]),(interior[-1][1],R)]
  else:intervals=[(L,R)]
  for a,b in intervals:
   if a==b:continue
   assert b-a<=8*self.q,(s,self.q,L,R,a,b)
   u=max(L,a-len(P)+1);v=min(R,b+len(P)-1)
   if not brute_cov(s[u:v],P,a-u,b-u):return False
  return True

def exhaustive_local():
 count=0
 for sig,nmax in [(2,8),(3,5)]:
  for n in range(1,nmax+1):
   for S in product(range(sig),repeat=n):
    for L in range(n):
     for R in range(L+1,n+1):
      q=n;packs=packages(S,L,R,q)
      for P in {S[i:j] for i in range(n) for j in range(i+1,n+1)}:
       assert membership(P,packs)==int(brute_cov(S,P,L,R));count+=1
 print('LOCAL PACKAGES',count,'cases PASS',flush=True)

def stress():
 rng=Random(82571);edits=queries=rebuilds=0
 for it in range(100):
  sig=2+it%3;s=tuple(rng.randrange(sig) for _ in range(it%50+1));scales={q:Scale(s,q) for q in [1,2,4,8,16,32]}
  for _ in range(75):
   op=rng.randrange(3)
   if not s:op=0
   p=rng.randrange(len(s)+(op==0));c=rng.randrange(sig)
   for DS in scales.values():DS.update(op,p,c)
   s=s[:p]+((c,) if op!=1 else ())+s[p+(op!=0):];edits+=1
   if not s:continue
   for _ in range(15):
    L=rng.randrange(len(s));R=rng.randrange(L+1,len(s)+1)
    a=rng.randrange(len(s));b=rng.randrange(a+1,min(len(s),a+32)+1)
    # mix arbitrary and true border candidates
    if rng.randrange(2):
     ell=rng.randrange(1,min(R-L,32)+1);P=s[L:L+ell]
    else:P=s[a:b];ell=len(P)
    q=1<<(ell-1).bit_length();DS=scales[q]
    assert DS.query(P,L,R)==brute_cov(s[L:R],P),(s,P,L,R,q);queries+=1
  rebuilds+=sum(DS.changed for DS in scales.values())
 print('DYNAMIC',edits,'edits',queries,'queries',rebuilds,'rebuilt records PASS',flush=True)
if __name__=='__main__':
 exhaustive_local();stress()
