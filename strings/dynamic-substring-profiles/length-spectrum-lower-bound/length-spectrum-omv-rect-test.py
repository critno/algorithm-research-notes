from collections import Counter
from random import Random
from itertools import product

def counts(s,k,q):
 C=Counter(s[i:i+k] for i in range(len(s)-k+1))
 return sum(v>=q for v in C.values()),sum(v==q for v in C.values())

def symbols(M,q):
 nr=len(M);nc=len(M[0]);C=8*nr+10;B=C+5;r=(3*nc).bit_length();L=11+2*r
 code={}
 for x in range(3*nc+1):
  e=0 if x==0 else 1
  payload=bytes(v for z in range(r-1,-1,-1) for v in ((1 if (x>>z)&1 else 0),1))
  code[x]=bytes([e,1])+b'\x00'*6+b'\x01'+payload+bytes([1,e])
  assert len(code[x])==L
 S=[0];pos=[];E=[]
 def add(Z):
  S.extend(Z);S.append(0)
 for j in range(nc):
  a=3*j+1;b=a+1;c=a+2
  # staircase: x=i+1, upper diagonal C-3i-1 +2bit
  for i in range(nr):
   x=i+1;F=C-4*i-2+2*M[i][j]
   for _ in range(2):add([a]*x+[b]+[a]*F)
  for _ in range(max(2,q+1)):
   add([b]+[a]*B);add([a]*B+[b]);add([a]*(2*B))
  for _ in range(q-1):add([a]*B+[b]+[a]*B)
  S.extend([a]*B);pos.append(len(S));S.append(c);S.extend([a]*B);S.append(0)
  cc=code[c];others=[code[t] for t in (a,b,0)]
  E.append(sum(all(cc[-w:]!=z[-w:] for z in others) for w in range(1,L))+sum(all(cc[:w]!=z[:w] for z in others) for w in range(1,L)))
 return S,pos,C,B,L,code,E

def test(M,q,vectors):
 nr=len(M);nc=len(M[0]);S,pos,C,B,L,code,E=symbols(M,q)
 T=b''.join(code[x] for x in S)
 # synchronization: actual marker occurs once at intended offset in every codeword
 occ=[i for i in range(len(T)-5) if T[i:i+6]==b'\x00'*6]
 assert occ==[i*L+2 for i in range(len(S))]
 lens=[L*(C-3*i+1) for i in range(nr)]
 base=[counts(T,k,q) for k in lens]
 sbase=[counts(tuple(S),k//L,q) for k in lens]
 qs=0
 for v in vectors:
  S2=S.copy()
  for j,e in enumerate(v):
   if e:S2[pos[j]]=3*j+2
  T2=b''.join(code[x] for x in S2)
  for i,k in enumerate(lens):
   got=counts(T2,k,q);sgot=counts(tuple(S2),k//L,q)
   if q==1:
    delta=sum(-L*(i+M[i][j])-2-E[j] for j in range(nc) if v[j])
    sdelta=sum(-i-M[i][j]-2 for j in range(nc) if v[j])
   else:
    delta=sum(k-L+1-L*(i+M[i][j])-2 for j in range(nc) if v[j])
    sdelta=sum(k//L-i-M[i][j]-2 for j in range(nc) if v[j])
   assert got==tuple(x+delta for x in base[i]),(M,q,v,i,k,L,E,base[i],got,delta)
   assert sgot==tuple(x+sdelta for x in sbase[i]),(M,q,v,i,sgot,sbase[i],sdelta)
   qs+=1
 return qs

if __name__=='__main__':
 rng=Random(1328);matrices=total=0
 for m in range(1,3):
  for bits in product(range(2),repeat=m*m):
   M=[bits[i*m:(i+1)*m] for i in range(m)]
   for q in [1,2,3]:
    total+=test(M,q,list(product(range(2),repeat=m)));matrices+=1
 print('EXHAUSTIVE',matrices,'matrix/q cases',total,'binary AND symbol spectrum queries PASS',flush=True)
 for m in [3,4,5]:
  for _ in range(6):
   M=[[rng.randrange(2) for j in range(m)] for i in range(m)]
   for q in [1,2,3]:
    V=[tuple(rng.randrange(2) for _ in range(m)) for _ in range(4)]
    total+=test(M,q,V);matrices+=1
 for nr,nc in [(5,2),(8,2),(7,3),(12,2),(2,5)]:
  for _ in range(3):
   M=[[rng.randrange(2) for j in range(nc)] for i in range(nr)]
   for q in [1,2,3]:
    V=[tuple(rng.randrange(2) for _ in range(nc)) for _ in range(4)]
    total+=test(M,q,V);matrices+=1
 print('TOTAL including rectangular',matrices,'matrix/q cases',total,'binary AND symbol exact/threshold spectrum queries PASS',flush=True)
