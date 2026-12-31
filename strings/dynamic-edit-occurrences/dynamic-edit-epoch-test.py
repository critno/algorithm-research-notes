from random import Random
from importlib.machinery import SourceFileLoader
from pathlib import Path
v=SourceFileLoader('editidx',str(Path(__file__).with_name('dynamic-edit-count-test.py'))).load_module()
frontier=SourceFileLoader('hidx',str(Path(__file__).resolve().parent.parent / 'dynamic-hamming-occurrences' / 'dynamic-hamming-index-test.py')).load_module().frontier
prefed=v.prefed
def run():
 rng=Random(92714);edits=queries=events=multis=0
 for z in range(50):
  k=z%4;K=1+z%8;cap=K+k;E=21+z%17
  n=1+z%24;live=[(i,rng.randrange(3)) for i in range(n)];order=list(range(n));uid=n
  def lookup():
   S=tuple(c for _,c in live)
   return {h:S[i:i+cap] for i,(h,_) in enumerate(live)}
  active=lookup();snaps={0:active.copy()};hist=[]
  def apply(h,w,sgn):
   nonlocal events
   hist.append((w,h,sgn));events+=1
   if sgn==-1:
    assert active[h]==w;del active[h]
   else:
    assert h not in active;active[h]=w
   if len(hist)%E==0:snaps[len(hist)]=active.copy()
  for _ in range(80):
   old=lookup();n=len(live);op=rng.randrange(3) if n else 0;p=rng.randrange(n+(op==0)) if n else 0
   if op==0:
    a=order.index(live[p-1][0])+1 if p else 0;b=order.index(live[p][0]) if p<n else len(order)
    order.insert(rng.randrange(a,b+1),uid);live.insert(p,(uid,rng.randrange(3)));uid+=1
   elif op==1:live.pop(p)
   else:
    h,_=live[p];live[p]=(h,rng.randrange(3))
   new=lookup()
   R=[(h,w) for h,w in old.items() if new.get(h)!=w];A=[(h,w) for h,w in new.items() if old.get(h)!=w]
   assert len(R)+len(A)<=2*cap+2
   for h,w in R:apply(h,w,-1)
   for h,w in A:apply(h,w,1)
   assert active==new;edits+=1
   t=len(hist);btime=max(0,(t//E-1)*E);base=[(w,h,1) for h,w in snaps[btime].items()]
   logs=[];j=btime
   while j<t:
    s=min(E,t-j)
    logs.extend(hist[j+a:j+b] for a,b in frontier(s));j+=s
   S=tuple(c for _,c in live);n=len(S)
   if not S:continue
   for _ in range(8):
    m=rng.randrange(1,K+1);P=tuple(rng.randrange(3) for _ in range(m));L=rng.randrange(n);R=rng.randrange(L,n)
    lo=order.index(live[L][0]);hi=order.index(live[R][0])
    def calc(rows):return sum(sgn for w,h,sgn in rows if lo<=order.index(h)<=hi and prefed(P,w)<=k)
    got=calc(base)+sum(calc(rows) for rows in logs)
    # brute uses full uncapped suffix and counts each start once
    exp=sum(prefed(P,S[j:])<=k for j in range(L,R+1))
    assert got==exp,(S,P,k,K,L,R,got,exp)
    queries+=1
 # Explicit case where counting possible ends is wrong.
 P=(0,0);W=(0,0,0,0);k=1
 assert prefed(P,W)<=k
 # prefix lengths 1,2,3 all within threshold, but one start only
 assert sum(abs(len(P)-j)<=k for j in range(len(W)+1))==3
 print('DYNAMIC EDIT EPOCH',edits,'edits',events,'signed events',queries,'distinct-start queries PASS; multi-end example PASS')
if __name__=='__main__':run()
