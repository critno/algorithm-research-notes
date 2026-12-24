"""Finite checks of the active strip and reverse fragment address lemmas."""
from grid import Grid,power
from itertools import permutations
from random import Random
import sys

stats = dict(insertions=0,cells=0,active_marks=0,restored_fragments=0,
             exit_records=0,highest_records=0,peak_mark_keys=0)
def check(before,p,x):
    a = before.a[:]
    a[p] = x
    after = Grid(a,before.m)
    stats['insertions'] += 1
    seen = set()
    for tag in before.words.keys()|after.words.keys():
        g,h,lo = tag
        mid,hi = lo+(1<<(h-1)),lo+(1<<h)
        w = g&-g
        near = a[p+1:g] if p<g else a[g:p]
        z = max((v for v in near if v and v<x),default=0)
        active = g-w<=p<g+w and lo<x<=hi and not any(v and x<v<=hi for v in near)
        def inside(v): return active and z<v<=x
        def rest(ids):
            return tuple(i for i in ids if not inside(a[i]))
        stats['cells'] += 1
        assert rest(before.words.get(tag,()))==rest(after.words.get(tag,()))
        oldd,newd = before.cuts.get(tag,0),after.cuts.get(tag,0)
        if oldd!=newd:
            assert all(not v or (active and v==z) or inside(v) for v in (oldd,newd)),(a,p,tag,oldd,newd)
        for ds in (before,after):
            for y in ds.labels.get(tag,set())|{ds.cuts.get(tag,0)}:
                if not inside(y): continue
                seen.add((g,y))
                stats['active_marks'] += 1
                # At least one local source on the same active chain.
                node = tag
                while ds.cuts.get(node,0)!=y:
                    _,k,l = node
                    k += 1
                    assert k<=ds.hv
                    l = l//(1<<k)*(1<<k)
                    node = g,k,l
                    assert not any(v and x<v<=l+(1<<k) for v in near)
        for c in (0,1):
            def word(ds):
                if tag not in ds.pieces[c]: return ()
                return tuple(ds.coord(c,i) for i in ds.pieces[c][tag].word)
            b,e = word(before),word(after)
            assert rest(b)==rest(e),(a,p,tag,z,b,e)
            if b!=e and b and (p>=g if not c else p<g) and x<=mid and a[b[-1]]<x:
                assert not e
                ps = before.pieces[c][tag]
                for frag in ps.fragments:
                    y = before.a[before.coord(c,frag[-1])]
                    assert inside(y) and (y==a[b[-1]] or y in before.labels[tag])
                    stats['restored_fragments'] += 1
            for ds in (before,after):
                for i in ds.words.get(tag,()):
                    if (i>=g)!=bool(c): continue
                    v = ds.a[i]
                    par = g,h+1,lo//(2<<h)*(2<<h)
                    if h==ds.hv:
                        assert not ds.labels[tag]
                        stats['highest_records'] += 1
                    elif par[2]==lo and v>ds.cuts[par]:
                        assert all(y<v for y in ds.labels[tag]),(ds.a,tag,v,ds.labels[tag])
                        stats['exit_records'] += 1
    stats['peak_mark_keys'] = max(stats['peak_mark_keys'],len(seen))

def main(full):
    for n in range(2,7 if full else 5):
        for a in permutations(range(1,n+1)):
            for p,x in enumerate(a):
                b = list(a)
                b[p] = None
                check(Grid(b,power(n)),p,x)
    rng = Random(1010107)
    for n in (8,13,24,32,65):
        m = power(2*n)
        for j in range(100 if full else 5):
            b = rng.sample(range(1,m+1),n)
            if j%4==1: b.sort()
            if j%4==2: b.sort(reverse=True)
            p = rng.randrange(n)
            x,b[p] = b[p],None
            check(Grid(b,m),p,x)
    print('PASS dirty',' '.join('%s=%d'%v for v in stats.items()))
if __name__=='__main__': main('--full' in sys.argv)

