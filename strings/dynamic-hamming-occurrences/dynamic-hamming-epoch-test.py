from random import Random
from importlib.machinery import SourceFileLoader
from pathlib import Path
v=SourceFileLoader('hidx',str(Path(__file__).with_name('dynamic-hamming-index-test.py'))).load_module()
frontier,brute=v.frontier,v.brute

def run():
 rng=Random(14215);qcount=edits=events=0;maxchanges=0;cancellations=0
 for z in range(100):
  K=1+z%9;E=19+2*(z%11)
  n=1+z%30
  living=[(i,rng.randrange(3)) for i in range(n)];order=list(range(n));uid=n
  def current():
   s=tuple(c for _,c in living)
   return {h:s[i:i+K] for i,(h,_) in enumerate(living)}
  active=current();snaps={0:active.copy()};history=[]
  def apply(h,w,sgn):
   nonlocal events
   history.append((w,(h,),sgn));events+=1
   if sgn==-1:
    assert active[h]==w;del active[h]
   else:
    assert h not in active;active[h]=w
   if len(history)%E==0:snaps[len(history)]=active.copy()
  for _ in range(120):
   old=current();n=len(living);op=rng.randrange(3)
   if n==0:op=0
   p=rng.randrange(n+(op==0)) if n else 0
   if op==0:
    # insert among retained tombstones between adjacent live nodes, preserving their order
    lo=order.index(living[p-1][0])+1 if p else 0
    hi=order.index(living[p][0]) if p<n else len(order)
    order.insert(rng.randrange(lo,hi+1),uid);living.insert(p,(uid,rng.randrange(3)));uid+=1
   elif op==1:living.pop(p)
   else:
    h,_=living[p];living[p]=(h,rng.randrange(3))
   new=current()
   diffold=[(h,w) for h,w in old.items() if new.get(h)!=w]
   diffnew=[(h,w) for h,w in new.items() if old.get(h)!=w]
   assert len(diffold)+len(diffnew)<=2*K+2
   maxchanges=max(maxchanges,len(diffold)+len(diffnew));edits+=1
   for h,w in diffold:apply(h,w,-1)
   for h,w in diffnew:apply(h,w,1)
   assert active==new
   t=len(history);Ebase=max(0,(t//E-1)*E)
   base=[(w,(h,),1) for h,w in snaps[Ebase].items()]
   logs=[];p0=Ebase
   while p0<t:
    size=min(E,t-p0)
    for a,b in frontier(size):logs.append(history[p0+a:p0+b])
    p0+=size
   assert len(logs)<=8*(E.bit_length()+1)
   assert sum(map(len,logs))==t-Ebase
   if not living:continue
   s=tuple(c for _,c in living);n=len(s)
   for _ in range(12):
    m=rng.randrange(1,min(K,n)+1);k=rng.randrange(4)
    if rng.randrange(2):P=s[(p1:=rng.randrange(n-m+1)):p1+m]
    else:P=tuple(rng.randrange(4) for _ in range(m))
    L=rng.randrange(n-m+1);R=rng.randrange(L,n-m+1)
    l=order.index(living[L][0]);r=order.index(living[R][0])
    fil=lambda meta:l<=order.index(meta[0])<=r
    got=brute(base,P,k,fil)+sum(brute(B,P,k,fil) for B in logs)
    expect=sum(sum(a!=b for a,b in zip(P,s[j:j+m]))<=k for j in range(L,R+1))
    assert got==expect,(s,K,E,L,R,P,k,got,expect);qcount+=1
    cancellations+=sum(1 for B in logs for w,(h,),sign in B if sign<0 and h not in active and fil((h,)))
 print('EPOCH CANCELLATION',edits,'edits',events,'signed events',qcount,'interval queries',cancellations,'retired-position negative contributions; max records per edit',maxchanges,'PASS')
if __name__=='__main__':run()
