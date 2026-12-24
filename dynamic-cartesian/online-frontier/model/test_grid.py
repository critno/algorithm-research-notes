from online import *
from compact import Compact
from itertools import permutations
import random

def test():
    grids = occurrences = checks = edits = changes = 0
    for n in range(1,7):
        for a in permutations(range(1,n+1)):
            g = Grid(a)
            grids += 1
            for c in (0,1):
                occurrences += g.check(c)
                ds = Dyadic(g.n,g.schedule(c))
                for x,lst in enumerate(g.requirements(c)):
                    for b,d,w in lst:
                        assert ds.common(x,b,d)==w
    print('PASS geometry permutations=%d point_fragment_incidents=%d'%(grids,occurrences),flush=True)
    rng = random.Random(235761)
    for n in (1,2,3,4,5,7,8,10,13,16):
        for style in range(3):
            a = list(range(n))
            if style==1: a.reverse()
            if style==2: rng.shuffle(a)
            both = [Online(a,LiteralTree,mode) for mode in ('dyadic','episode')]
            for t in range(12):
                # The next operation can depend on the preceding answers.
                for l in range(n):
                    for r in range(l,n):
                        expected = oracle(a,l,r,LiteralTree)
                        for ds in both:
                            assert ds.query(l,r)==expected,(ds.mode,a,l,r)
                            checks += 1
                pos = (rng.randrange(n)+expected[0])%n
                val = (-1 if t%2 else 1)*(100*n+t)
                if t%3==0:
                    val = rng.choice([v for v in range(-n,n+1) if v not in a])
                a[pos] = val
                for ds in both: ds.edit(pos,val)
                edits += 1
            for ds in both:
                assert ds.query(0,n-1)==oracle(a,0,n-1,LiteralTree)
                checks += 1
    print('PASS online backends=2 edits_per_backend=%d literal_tree_comparisons=%d'%(edits,checks),flush=True)
    for n in (5,8,15,24,32):
        m = power(3*n)
        a = rng.sample(range(1,m+1),n)
        g = Grid(a,m)
        for c in (0,1):
            table = Compact(g.n,2*g.tmax)
            earlier = [set() for _ in g.schedule(c)]
            for t in range(21):
                if t%2==1:
                    p = rng.randrange(n)
                    a[p] = None
                elif t:
                    a[p] = rng.choice([i for i in range(1,m+1) if i not in a])
                h = Grid(a,m)
                sc = h.schedule(c)
                migrate(h.n,earlier,sc,table)
                h.check(c,table)
                changes += 1
                earlier = sc
    print('PASS fixed_universe grid_states_with_cache=%d'%changes)
if __name__=='__main__': test()
