from itertools import product
from random import Random
from importlib.machinery import SourceFileLoader
v=SourceFileLoader('sus','string-research/dynamic-sus-test.py').load_module()
lce,lcs,run,rect_interval,intersect=v.lce,v.lcs,v.run,v.rect_interval,v.intersect

def weight_moving(lo,hi,d,H,clo,chi):
 if lo>hi or clo>chi:return []
 clips=rect_interval(clo,chi,d); out=[]
 points=sorted({0,d,lo%d,hi%d+1})
 for r,s in zip(points,points[1:]):
  if r==s:continue
  A=-((r-lo)//d)
  B=(hi-r)//d
  if A>B:continue
  # F(t-A) - F(t-B-1) - F(t-A-H-1) + F(t-B-H-2).
  for p,w in [(A,1),(B+1,-1),(A+H+1,-1),(B+H+2,1)]:
   for clip in clips:
    z=intersect((p,clip[1],r,s-1),clip)
    if z is not None:out.append((*z,w,w*(1-p)))
 return out

def slope_le(a,b,c,d):
 # slope(a,b)<=slope(c,d), x coordinates strictly increasing locally
 return (b[1]-a[1])*(d[0]-c[0])<=(d[1]-c[1])*(b[0]-a[0])
def right_tangent(P,R):
 # choose leftmost minimizer slope(P,R[j])
 lo,hi=0,len(R)-1
 while lo<hi:
  j=(lo+hi)//2
  if slope_le(P,R[j],P,R[j+1]):hi=j
  else:lo=j+1
 return lo

def merge(L,R):
 # choose first left edge whose extension has some right point below
 if not L:return R
 if not R:return L
 lo,hi=0,len(L)-1
 while lo<hi:
  i=(lo+hi)//2
  j=right_tangent(L[i],R)
  if slope_le(L[i],L[i+1],L[i],R[j]):lo=i+1
  else:hi=i
 i=lo; j=right_tangent(L[i],R)
 return L[:i+1]+R[j:]
def hull(P):
 h=[]
 for p in P:
  while len(h)>=2 and not slope_le(h[-2],h[-1],h[-1],p):h.pop()
  h.append(p)
 return h

def verify_hull(P,rng):
 if len(P)<=1:return
 i=rng.randrange(1,len(P)); L=hull(P[:i]);R=hull(P[i:]);H=merge(L,R);G=hull(P)
 # collinear points may be kept or dropped; verify same shape
 assert all(slope_le(H[j-1],H[j],H[j],H[j+1]) for j in range(1,len(H)-1))
 def strict(P):
  z=[]
  for p in P:
   while len(z)>=2 and slope_le(z[-1],p,z[-2],z[-1]):z.pop()
   z.append(p)
  return z
 assert strict(H)==strict(G),(P,L,R,H,G)
 assert min(p[1] for p in H)==min(p[1] for p in P)

def rect_min(rects,D,d,n,rng):
 Q,R=divmod(D,d)
 if R+1<d:rects.append((Q,Q,R+1,d-1,0,n+1))
 ts={0,Q+1};rs={0,d}
 for a,b,c,e,w,z in rects:ts.update([a,b+1]);rs.update([c,e+1])
 Ts=sorted({t for a,b in zip(sorted(ts),sorted(ts)[1:]) for t in [a,b-1]})
 Rs=sorted(rs)
 best=None;wit=None
 for r,s in zip(Rs,Rs[1:]):
  if r==s:continue
  P=[(t,sum(w*t+z for a,b,c,e,w,z in rects if a<=t<=b and c<=r<=e)) for t in Ts]
  verify_hull(P,rng)
  t,y=min(P,key=lambda x:x[1])
  if best is None or y<best:best=y;wit=t*d+r
 assert 0<=wit<=D
 return best,wit

def counts(s,a,m,D,rng):
 n=len(s); P=s[a:a+m]; B=m//2+1;aps=[]
 for st in range(0,n-m+1,B):
  A=[q for q in range(st,min(st+B,n-m+1)) if s[q:q+m]==P]
  if len(A)==1:aps.append((A[0],0,0))
  elif len(A)>1:aps.append((A[0],A[1]-A[0],len(A)-1))
 ds={d for q,d,h in aps if d};assert len(ds)<=1
 d=next(iter(ds),1); out=[]
 def emit(q):
  if q==a:return
  L=lcs(s,a,q);R=lce(s,a+m,q+m)
  out.extend((*r,0,1) for r in rect_interval(max(0,D-R),min(D,L),d))
 for q,e,H in aps:
  if not e:emit(q);continue
  la,ra=run(s,a,m,d);lq,rq=run(s,q,m,d);A=a-la;B=ra-a-m
  es=sorted({(x-q)//d for x in [a,lq+A,rq-m-B] if q<=x<=q+H*d and (x-q)%d==0})
  for i in es:emit(q+i*d)
  for low,high in zip([-1]+es,es+[H+1]):
   low+=1;high-=1
   if low>high:continue
   first=q+low*d
   out.extend(weight_moving(D-rq+first+m,first-lq,d,high-low,max(0,D-B),min(D,A)))
 vals=[sum(w*(x//d)+z for u,v,r,s,w,z in out if u<=x//d<=v and r<=x%d<=s) for x in range(D+1)]
 expected=[sum(s[j:j+m+D]==s[a-x:a+m+D-x] for j in range(n-m-D+1))-1 for x in range(D+1)]
 assert vals==expected,(s,a,m,D,d,out,vals,expected)
 minimum,witness=rect_min(out,D,d,n,rng)
 assert minimum==min(expected) and expected[witness]==minimum
 return minimum,witness

def check(s,L,R,ell,rng):
 lo=max(0,R-ell);hi=min(L,len(s)-ell);B=(hi-lo+2)//2
 A=[]
 for b in range(lo,hi+1,B):
  e=min(b+B-1,hi);z,x=counts(s,e,b+ell-e,e-b,rng)
  A.append((z+1,e-x))
 ans,i=min(A)
 vals=[sum(s[j:j+ell]==s[a:a+ell] for j in range(len(s)-ell+1)) for a in range(lo,hi+1)]
 assert ans==min(vals) and vals[i-lo]==ans

if __name__=='__main__':
 rng=Random(134836)
 for i in range(40000):
  n=rng.randrange(2,150);P=[(x,rng.randrange(-200,201)) for x in sorted(rng.sample(range(1000),n))]
  verify_hull(P,rng)
 print('HULL TANGENTS 40000 random PASS',flush=True)
 num=total=0
 for sig,maxn in [(2,8),(3,5)]:
  for n in range(1,maxn+1):
   for w in product(range(sig),repeat=n):
    num+=1
    for L in range(n):
     for R in range(L+1,n+1):
      for ell in range(R-L,n+1):check(w,L,R,ell,rng);total+=1
 print('EXHAUSTIVE',num,'texts',total,'frequency cases PASS',flush=True)
 edits=queries=0
 for i in range(90):
  s=[rng.randrange(2+i%5) for _ in range(10+i%60)]
  for _ in range(60):
   p=rng.randrange(len(s)+1);op=rng.randrange(3)
   if op==0 or not s:s.insert(p,rng.randrange(2+i%5))
   elif op==1:s.pop(min(p,len(s)-1))
   else:s[min(p,len(s)-1)]=rng.randrange(2+i%5)
   edits+=1
   if not s:continue
   for _ in range(12):
    a=rng.randrange(len(s));b=rng.randrange(a+1,len(s)+1);ell=rng.randrange(b-a,len(s)+1)
    check(s,a,b,ell,rng);queries+=1
 print('DYNAMIC',edits,'edits',queries,'frequency cases PASS',flush=True)
