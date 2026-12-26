"""Finite diagnostics only. No asymptotic threshold is asserted."""
from grid import Grid,power
from random import Random
from dyadic import cut_schedule
from itertools import chain

def diffsets(x,y):
    return set().union(*(a^b for a,b in zip(x,y)))

def analyse(old,new):
    q = [0]*6
    for g in [old,new]:
        for (seam,h,lo),members in g.labels.items():
            assert members.issubset({g.a[x] for x in g.words[seam,h,lo]})
        seen = set()
        for (seam,h,lo),w in g.words.items():
            for x in w:
                ident = (h,lo,x,x<seam)
                assert ident not in seen
                seen.add(ident)
    for c in (0,1):
        a,b = old.schedule(c),new.schedule(c)
        q[0] += sum(len(x^y) for x,y in zip(a,b))//2
        q[1] += len(diffsets(a,b))
        q[2] += len(diffsets(cut_schedule(old,c),cut_schedule(new,c)))
        # Count changed fragments by literal comparison.
        left = old.pieces[c]
        for tag,p in new.pieces[c].items():
            old_words = set(left[tag].fragments) if tag in left else set()
            q[3] += sum(w not in old_words for w in p.fragments)
    marks = set()
    for t in old.labels.keys()|new.labels.keys():
        x = old.labels.get(t,set()) ^ new.labels.get(t,set())
        q[4] += len(x)
        marks.update((t[0],v) for v in x)
    q[5] += len(marks)
    return q

if __name__=='__main__':
    rng = Random(918273)
    print('n edits row_diffs edges edges_with_extra_cuts new_parts changed_marks distinct_seam_key')
    for n in [8,16,32,64]:
        m = power(n*2)
        top = [0]*6
        count = 0
        for i in range(24):
            a = rng.sample(range(1,m+1),n)
            if i%4==0: a.sort()
            elif i%4==1: a.sort(reverse=True)
            elif i%4==2:
                a.sort()
                a = list(chain.from_iterable(zip(a[:n//2],reversed(a[n//2:]))))
            p = rng.randrange(n)
            u = Grid(a,m)
            a[p] = None
            v = Grid(a,m)
            for old,new in ((u,v),(v,u)):
                top = list(map(max,top,analyse(old,new)))
                count += 1
        print(n,count,*top,flush=True)
