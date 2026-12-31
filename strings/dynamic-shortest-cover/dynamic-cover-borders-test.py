from itertools import product
from random import Random
from importlib.machinery import SourceFileLoader
v=SourceFileLoader('dct','string-research/dynamic-cover-test.py').load_module()
brute_cov=v.brute_cov

def solve(s):
 n=len(s);allb=[i for i in range(1,n+1) if s[:i]==s[n-i:]]
 A=[];q=1
 while q<=n:
  B=[i for i in allb if q<=i<2*q]
  q*=2
  if not B:continue
  if len(B)>=3:
   p=B[1]-B[0];assert B==list(range(B[0],B[-1]+1,p))
   assert all(next(d for d in range(1,i+1) if s[:i-d]==s[d:i])==p for i in B[1:])
  if brute_cov(s,s[:B[0]]):A.append(B[0])
  C=B[1:];lo,hi=0,len(C)
  while lo<hi:
   mid=(lo+hi)//2
   if brute_cov(s,s[:C[mid]]):lo=mid+1
   else:hi=mid
  A+=C[:lo]
 expected=[i for i in allb if brute_cov(s,s[:i])]
 assert A==expected,(s,A,expected)
 return len(A)
if __name__=='__main__':
 count=vals=0
 for sig,nmax in [(2,13),(3,8)]:
  for n in range(1,nmax+1):
   for s in product(range(sig),repeat=n):vals+=solve(s);count+=1
 rng=Random(992);random_cases=0
 for _ in range(4000):
  n=rng.randrange(1,150);P=tuple(rng.randrange(3) for _ in range(rng.randrange(1,n+1)));s=(P*((n+len(P)-1)//len(P)))[:n]
  if rng.randrange(3)==0:
   s=list(s);s[rng.randrange(n)]=rng.randrange(3);s=tuple(s)
  vals+=solve(s);random_cases+=1
 print('BORDER PROGRESSIONS',count,'exhaustive texts',random_cases,'periodic/random texts',vals,'reported cover lengths PASS',flush=True)
