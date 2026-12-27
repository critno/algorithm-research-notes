"""Check search choices for the restored crossing of c. Explicit range oracles.
There is no 2-D arbitrary-key interval predecessor primitive in the routine.
Only one complete value box at a time may be used by a range oracle.
"""
from itertools import permutations
from collections import Counter,defaultdict
from random import Random
from grid import power
import sys

stats = Counter()
def test(a,p,m):
    n = power(len(a))
    a = a+[0]*(n-len(a))
    x = a[p]
    levels = []
    for h in range(m.bit_length()):
        w = 1<<h
        u = ((x-1)//w)*w
        levels.append((u,u+w))
    def val(i): return a[i] if i is not None else 0
    def choose(i,j): return i if val(i)>=val(j) else j
    def best(d,left,right,old=True):
        return max((i for i in range(left,right) if d[0]<a[i]<=d[1] and (not old or i!=p)),
                   key=val,default=None)
    def first(d,left,right,t,old=True):
        return next((i for i in reversed(range(left,right)) if d[0]<a[i]<=d[1] and
                    a[i]>t and (not old or i!=p)),None)
    def direct(d,L,g,R,old):
        c = val(best(d,g,R,old))
        j = first(d,L,g,c,old)
        y = best(d,L if j is None else j+1,g,old)
        return c,j,y
    def check(d,L,g,R,j,y):
        assert (j,y)==direct(d,L,g,R,True)[1:],(a,p,d,L,g,R,j,y,direct(d,L,g,R,True))
    # Per-value-level data, independent of the seam.
    q = {d:first(d,0,p,x) for d in levels}
    yq = {d:best(d,q[d]+1,p) for d in levels if q[d] is not None}
    once = Counter()
    for k in range(1,n.bit_length()):
        L = (p>>k)<<k
        R = L+(1<<k)
        g = (L+R)//2
        left,right = defaultdict(list),defaultdict(list)
        for d in levels:
            c,j,y = direct(d,L,g,R,False)
            oldc,oldj,oldy = direct(d,L,g,R,True)
            stats['cells']+=1
            if (c,j,y)==(oldc,oldj,oldy): continue
            if p>=g:
                assert c==x
                if j is not None:
                    once[d,'right']+=1
                elif oldc:
                    right[oldc].append(d)
                else:
                    check(d,L,g,R,first(d,L,g,0),None)
                    stats['empty_c']+=1
            elif c>x:
                assert y==p
                once[d,'left']+=1
            else:
                assert j==p and c<x
                if not c:
                    check(d,L,g,R,first(d,L,g,0),None)
                    stats['empty_c']+=1
                else:
                    left[c].append(d)
        assert len(left)<=1 and len(right)<=1
        for c,ds in right.items():
            b = min(ds,key=lambda d:d[0])
            j = first(b,L,g,c)
            y = best(b,L if j is None else j+1,g)
            for d in ds:
                check(d,L,g,R,j,y if val(y)>d[0] else None)
                stats['right_batch']+=1
        for c,ds in left.items():
            j0 = first(min(ds,key=lambda d:d[1]),L,p,c)
            winner = j0 if val(j0)<x else None
            shared = []
            for d in ds:
                near = best(d,p+1,g)
                if q[d] is not None and q[d]>=L and (winner is None or q[d]>winner):
                    check(d,L,g,R,q[d],choose(yq[d],near))
                    stats['by_level']+=1
                elif winner is not None:
                    shared.append(d)
                else:
                    check(d,L,g,R,None,best(d,L,g))
                    stats['no_successor']+=1
            if shared:
                b = min(shared,key=lambda d:d[0])
                y0 = best(b,winner+1,p)
                for d in shared:
                    y = y0 if val(y0)>d[0] else None
                    check(d,L,g,R,winner,choose(y,best(d,p+1,g)))
                    stats['by_seam']+=1
    assert all(v<=1 for v in once.values())
    stats['direct_cases']+=sum(once.values())
    stats['edits']+=1

def run(full):
    for n in range(2,8 if full else 6):
        for a in permutations(range(1,n+1)):
            for p in range(n): test(list(a),p,power(n))
    rng = Random(919189)
    for n in (11,16,32,67):
        for i in range(500 if full else 20):
            test(rng.sample(range(1,power(3*n)+1),n),rng.randrange(n),power(3*n))
    print('PASS cross',' '.join('%s=%d'%p for p in sorted(stats.items())))
if __name__=='__main__': run('--full' in sys.argv)

