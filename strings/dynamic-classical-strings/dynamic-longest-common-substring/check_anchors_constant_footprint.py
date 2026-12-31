from random import Random
from itertools import product
from collections import Counter
r=4;F=r+40;Q=2*F+20
class Parser:
 def __init__(self):self.ids={};self.words={}
 def intern(self,key,word):
  if key not in self.ids:
   x=len(self.ids)+1;self.ids[key]=x;self.words[x]=word
  return self.ids[key]
 def marks(self,B,external):
  x=[a[0] for a in B]
  if external:x=[(1<<60)+i for i in range(r+1)]+x
  for _ in range(r):
   x=[2*(((u^v)&-(u^v)).bit_length()-1)+((v>>(((u^v)&-(u^v)).bit_length()-1))&1) for u,v in zip(x,x[1:])]
  if external:
   c=x[1:];return [0]+[i for i in range(2,len(B)-1) if c[i-1]>c[i]<c[i+1]]
  return [i for i in range(r+1,len(B)-1) if x[i-r-1]>x[i-r]<x[i-r+1]]
 def parse(self,s):
  A=[(self.intern(('c',c),c),i,i+1) for i,c in enumerate(s)];out=[];j=0
  while A:
   B=[];runs=[];i=0
   while i<len(A):
    t=i+1
    while t<len(A) and A[t][0]==A[i][0]:t+=1
    u=A[i][0];B.append((self.intern(('r',j,u,t-i),self.words[u]*(t-i)),A[i][1],A[t-1][2]));runs.append((i,t));i=t
   out.append((A,B,runs))
   if len(B)==1:break
   p=self.marks(B,True)+[len(B)];A=[]
   for i,t in zip(p,p[1:]):
    assert t-i>=2
    z=tuple(u[0] for u in B[i:t]);A.append((self.intern(('b',j,z),''.join(self.words[u] for u in z)),B[i][1],B[t-1][2]))
   j+=1
  return s,out
 def top(self,X,l,r0):
  s,lay=X;L,R=l,r0;l0,r0=l,r0;j=0;leftdesc=[];rightdesc=[]
  def footprint(A,a,b):return sum(u<b and a<v for _,u,v in A) if a<b else 0
  while True:
   A,B,runs=lay[j];cl=footprint(A,l0,L);cr=footprint(A,R,r0)
   stats['stages']+=1;stats['max_fringe']=max(stats['max_fringe'],cl,cr)
   assert max(cl,cr)<=F+8
   a=[x for x in A if L<=x[1] and x[2]<=R]
   assert a and a[0][1]==L and a[-1][2]==R
   if all(x[0]==a[0][0] for x in a):
    return leftdesc+[(a[0][0],len(a))]+rightdesc,('A',j,L-l0,R-l0,a[0][0],len(a))
   u=1;v=len(a)-1
   while u<len(a) and a[u][0]==a[0][0]:u+=1
   while v>0 and a[v-1][0]==a[-1][0]:v-=1
   leftdesc.append((a[0][0],u));rightdesc.insert(0,(a[-1][0],len(a)-v))
   x,y=a[u-1][2],a[v][1];mid=[z for z in B if x<=z[1] and z[2]<=y]
   marks=self.marks(mid,False)
   if len(marks)<2:
    assert len(mid)<=2*F
    return leftdesc+[(z[0],1) for z in mid]+rightdesc,('B',j,x-l0)
   h,t=marks[0],marks[-1]
   assert h<=F and len(mid)-t<=F
   leftdesc.extend((z[0],1) for z in mid[:h]);rightdesc=[(z[0],1) for z in mid[t:]]+rightdesc
   L,R=mid[h][1],mid[t][1]
   nextA=lay[j+1][0]
   dL=footprint(B,l0,L);dR=footprint(B,R,r0)
   assert dL<=cl+1+h and dR<=cr+1+len(mid)-t
   assert footprint(nextA,l0,L)<=dL//2+2 and footprint(nextA,R,r0)<=dR//2+2
   stats['raises']+=1;j+=1
stats=Counter()
p=Parser();rng=Random(1389)
def validate(T,start,x,tag):
 s,lay=T;kind,j=tag[:2];A,B,runs=lay[j]
 if kind=='B':
  z=tag[2];cut=start+z;bounds=[0]+[b[2] for b in B];i=bounds.index(cut)
  assert bounds[max(0,i-Q)]<=start and start+len(x)<=bounds[min(len(B),i+Q)]
  stats['B']+=1;return z
 _,_,lo,hi,Y,t=tag;w=p.words[Y];d=len(w);u=start+lo;v=start+hi
 i=next(i for i,b in enumerate(B) if b[1]<=u<=v<=b[2]);b=B[i];a,e=runs[i]
 L=x[:lo];compatible=len(L)<=Q*d and (w*Q).endswith(L)
 if not compatible:
  cut=lo;offset=(u-b[1])//d;assert offset<Q;stats['A_left']+=1
 else:
  cut=hi;off=0
  while (b[2]-start-hi)//d>Q:
   start+=d;off+=1;assert s[start:start+len(x)]==x
  stats['shifts']+=off;stats['A_right']+=1
  offset=(start+hi-b[1])//d;assert e-a-offset<=Q
 assert A[max(0,a-Q)][1]<=start and start+len(x)<=A[min(len(A)-1,e-1+Q)][2]
 return cut
def test(x,a,b,c,d):
 T=p.parse(a+x+b);U=p.parse(c+x+d);d1,tag=p.top(T,len(a),len(a+x));d2,g=p.top(U,len(c),len(c+x))
 assert d1==d2 and tag==g
 assert validate(T,len(a),x,tag)==validate(U,len(c),x,g)
 stats['pairs']+=1
for n in range(1,9):
 for w in product('ab',repeat=n):test(''.join(w),'bababa','abc','aabb','caba')
for i in range(1600):
 w=''.join(rng.choice('abcd') for _ in range(rng.randrange(1,40)))
 T=w*rng.randrange(3,120);a=rng.randrange(len(T));b=rng.randrange(a+1,len(T)+1)
 test(T[a:b],T[:a],T[b:],'abc'+w*rng.randrange(1,6),w*rng.randrange(1,5)+'cbd')
for i in range(1200):
 x=''.join(rng.choice('abcd') for _ in range(rng.randrange(1,600)))
 test(x,'abc'*rng.randrange(30),'bca'*rng.randrange(30),'abcd'*rng.randrange(30),'dcba'*rng.randrange(30))
for d in range(1,13):
 w=''.join(rng.choice('abcd') for _ in range(d))
 for n in range(1,26):test(w*n,'a'+w*130,w*150+'b','c'+w*120,w*100+'d')
print('PHYSICAL FRINGE AND FIXED-Q ANCHORS',dict(stats),'Q',Q,'PASS')
