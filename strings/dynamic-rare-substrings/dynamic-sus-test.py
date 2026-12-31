from itertools import product
from random import Random

def lce(s,i,j):
 n=len(s); a=0
 while i+a<n and j+a<n and s[i+a]==s[j+a]:a+=1
 return a
def lcs(s,i,j):
 a=0
 while i>a and j>a and s[i-a-1]==s[j-a-1]:a+=1
 return a

def run(s,q,m,d):
 # compare shifted parallel copies; LCE/LCS include exactly the outside region
 return q-lcs(s,q,q+d), q+m+lce(s,q+m-d,q+m)

def rect_interval(lo,hi,d):
 if lo>hi:return []
 q0,r0=divmod(lo,d); q1,r1=divmod(hi,d)
 if q0==q1:return [(q0,q0,r0,r1)]
 out=[(q0,q0,r0,d-1),(q1,q1,0,r1)]
 if q0+1<=q1-1:out.append((q0+1,q1-1,0,d-1))
 return out

def intersect(a,b):
 u,v,r,s=a; x,y,p,q=b
 c=(max(u,x),min(v,y),max(r,p),min(s,q))
 return c if c[0]<=c[1] and c[2]<=c[3] else None

def moving(lo,hi,d,h,cliplo,cliphi):
 # interval [lo+i*d,hi+i*d] for 0<=i<=h; clipped.
 if lo>hi or cliplo>cliphi:return []
 if hi-lo>=d-1:return rect_interval(max(lo,cliplo),min(hi+h*d,cliphi),d)
 out=[]
 for a,b,c,e in rect_interval(lo,hi,d):
  assert a==b
  for cl in rect_interval(cliplo,cliphi,d):
   z=intersect((a,b+h,c,e),cl)
   if z is not None:out.append(z)
 return out

def intervals(s,a,m,T):
 n=len(s); P=s[a:a+m]; B=m//2+1; aps=[]
 for st in range(0,n-m+1,B):
  A=[q for q in range(st,min(st+B,n-m+1)) if s[q:q+m]==P]
  if not A:continue
  if len(A)==1:aps.append((A[0],0,0));continue
  d=A[1]-A[0]
  assert A==list(range(A[0],A[-1]+1,d))
  p=next(p for p in range(1,m+1) if all(P[i]==P[i-p] for i in range(p,m)))
  assert d==p
  aps.append((A[0],d,len(A)-1))
 ds={d for q,d,h in aps if d}
 assert len(ds)<=1
 d=next(iter(ds),1)
 out=[]
 def emit(q):
  if q==a:return
  L=lcs(s,a,q); R=lce(s,a+m,q+m)
  out.extend(rect_interval(max(0,T-R),min(T,L),d))
 for q,e,h in aps:
  if not e:emit(q);continue
  la,ra=run(s,a,m,d); lq,rq=run(s,q,m,d)
  A=a-la; B=ra-a-m
  # exceptional equal boundaries, and self
  ex=set()
  for x in [a,lq+A,rq-m-B]:
   if q<=x<=q+h*d and (x-q)%d==0:ex.add((x-q)//d)
  es=sorted(ex)
  for i in es:emit(q+i*d)
  for low,high in zip([-1]+es,es+[h+1]):
   low+=1; high-=1
   if low>high:continue
   first=q+low*d
   out.extend(moving(T-rq+first+m,first-lq,d,high-low,max(0,T-B),min(T,A)))
  for j in range(h+1):
   p=q+j*d
   if j in ex:continue
   assert lcs(s,a,p)==min(A,p-lq)
   assert lce(s,a+m,p+m)==min(B,rq-p-m)
 # direct rectangle coverage comparison
 actual={x for x in range(T+1) if any(u<=x//d<=v and r<=x%d<=z for u,v,r,z in out)}
 expected={x for x in range(T+1) if 0<=a-x and a+m+T-x<=n and sum(s[j:j+m+T]==s[a-x:a+m+T-x] for j in range(n-m-T+1))>1}
 # caller guarantees every candidate x valid
 assert 0<=a-T and a+m+T<=n
 assert actual==expected,(s,a,m,T,d,out,actual,expected)
 return actual

def decide(s,L,R,k):
 lo=max(0,R-k); hi=min(L,len(s)-k)
 if lo>hi:return []
 ans=[]
 B=(hi-lo+2)//2
 for b in range(lo,hi+1,B):
  e=min(b+B-1,hi); a=e; m=b+k-e; T=e-b
  actual=intervals(s,a,m,T)
  ans += [a-x for x in range(T+1) if x not in actual]
 return sorted(ans)

def test(s,every=True,rng=None):
 n=len(s); ktests=0
 if not n:return 0
 Q=((L,R,k) for L in range(n) for R in range(L+1,n+1) for k in range(R-L,n+1)) if every else [(L,R,k) for L,R in [(rng.randrange(n),rng.randrange(n))] for L,R in [(min(L,R),max(L,R)+1)] for k in [rng.randrange(R-L,n+1)]]
 for L,R,k in Q:
  A=decide(s,L,R,k)
  B=[a for a in range(max(0,R-k),min(L,n-k)+1) if sum(s[j:j+k]==s[a:a+k] for j in range(n-k+1))==1]
  assert A==B,(s,L,R,k,A,B)
  ktests+=1
 return ktests

if __name__=='__main__':
 num=total=0
 for sig,maxn in [(2,9),(3,6)]:
  for n in range(1,maxn+1):
   for w in product(range(sig),repeat=n):
    total+=test(w);num+=1
 print('EXHAUSTIVE',num,'words',total,'queries PASS',flush=True)
 rng=Random(1385); edits=queries=0
 for it in range(80):
  s=[rng.randrange(2+it%5) for _ in range(15+it%50)]
  for z in range(60):
   op=rng.randrange(3); i=rng.randrange(len(s)+1)
   if op==0 or not s:s.insert(i,rng.randrange(2+it%5))
   elif op==1:s.pop(min(i,len(s)-1))
   else:s[min(i,len(s)-1)]=rng.randrange(2+it%5)
   edits+=1
   for _ in range(10):queries+=test(s,False,rng)
 print('DYNAMIC',edits,'edits',queries,'queries PASS',flush=True)
