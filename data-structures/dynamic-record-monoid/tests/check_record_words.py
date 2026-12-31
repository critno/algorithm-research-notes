"""Transparent semantic check, NOT the asymptotically fast implementation.

Models past-only dyadic frozen windows, inherited record exposure, true NGE
within unchanged native atoms, and immutable full-suffix record caches.
Uses direct scans on small snapshots to cross-check ordered noncommuting
record products, disjoint fresh source record positions, and the enlarged
fixed-component coordinate set U. The actual complexity proof uses the
geometry-reference directories + the source-history data structure.
"""
from random import Random
from collections import Counter
import argparse

LEFT, RIGHT = -1, 10001
# Before integer token x: 2*x; after: 2*x+1. Points are present at 2*x.
def points(snap, lo, hi):
    return sorted(x for x in snap if lo <= 2*x < hi)

def records(snap, lo, hi):
    out, top = [], None
    for x in points(snap, lo, hi):
        h = snap[x][0]
        if top is None or h > top:
            top = h
            out.append(x)
    return out

# Tuple concatenation is noncommutative; adjacent-pair labels contain
# both endpoint positions. A wrong permutation is therefore observable.
def word_product(snap, word):
    ans = ()
    for j, x in enumerate(word):
        if j:
            ans += (("edge", word[j-1], x),)
        ans += (("point", x, snap[x][0], snap[x][1]),)
    return ans

def summary(snap, word):
    if not word:
        return None
    return (word[0], word[-1], word_product(snap, word))

def combine(a, b):
    if a is None:
        return b
    if b is None:
        return a
    return (a[0], b[1], a[2] + (("edge", a[1], b[0]),) + b[2])

class Run:
    def __init__(self, rng, nslots, horizon, variable):
        self.rng = rng
        self.horizon = horizon
        self.stats = Counter()
        self.windows = []
        self.events = []
        self.boundaries = []
        self.snapshots = []
        if variable:
            initial = rng.sample(range(80), nslots)
            universe = list(range(80))
        else:
            initial = list(range(nslots))
            universe = initial
        curr = {x: (rng.randrange(-8, 9), rng.randrange(10**6)) for x in initial}
        # Pre-generate only for the independent oracle. The window constructor
        # uses events before its start only; no actual future event for routing.
        for _ in range(horizon):
            self.snapshots.append(dict(curr))
            if rng.randrange(3):
                if variable and curr and rng.randrange(4) == 0:
                    x = rng.choice(list(curr))
                    curr.pop(x)
                else:
                    x = rng.choice(universe)
                    curr[x] = (rng.randrange(-8, 9), rng.randrange(10**6))
                self.events.append(("update", x))
                self.boundaries.append([])
            else:
                a, b = sorted((rng.choice(universe), rng.choice(universe)))
                lower = rng.randrange(-10, 10)
                actual = sorted(x for x in curr if a <= x <= b)
                start = next((x for x in actual if curr[x][0] >= lower), None)
                if start is None:
                    self.events.append(("query", None, a, b, lower))
                    self.boundaries.append([])
                else:
                    end = actual[-1]
                    self.events.append(("query", (2*start, 2*end+1), a, b, lower))
                    self.boundaries.append([start, end])
        self.snapshots.append(dict(curr))

    def visit(self, w):
        a, b = w.a, w.b
        if b-a > 1:
            mid = (a+b)//2
            self.visit(Window(self, a, mid, w))
            self.visit(Window(self, mid, b, w))
            return
        self.stats["events"] += 1
        e = self.events[a]
        if e[0] != "query":
            return
        self.stats["external_queries"] += 1
        cut, ql, qr, h = e[1:]
        truth = []
        top = h-1  # integer test keys, threshold >= h
        for x in sorted(w.snap):
            if ql <= x <= qr and w.snap[x][0] > top:
                top = w.snap[x][0]
                truth.append(x)
        if cut is None:
            assert not truth
            return
        l, r = cut
        w.open(l)
        w.open(r)
        got = [x for x in w.suffix(l) if 2*x < r]
        assert got == truth
        assert word_product(w.snap, got) == word_product(w.snap, truth)
        # Exercise the boundary-aware noncommutative summary algebra.
        k = self.rng.randrange(len(got)+1)
        aa = combine(summary(w.snap, got[:k]), summary(w.snap, got[k:]))
        assert aa == summary(w.snap, truth)

    def check_uniform_support(self):
        for w in self.windows:
            if w.parent is None:
                continue
            # Expanded interval: beginning of parent for right child (and
            # same as W for left child), ending at W's end. For verification
            # use true input coordinates and actual query-derived cuts only.
            begin = w.parent.a
            E = set()
            for t in range(begin, w.b):
                if self.events[t][0] == "update":
                    E.add(self.events[t][1])
                E.update(self.boundaries[t])
            base = self.snapshots[begin]
            U = set(E)
            versions = []
            es = [-1] + sorted(E) + [5001]
            for i in range(len(es)-1):
                xs = points(base, 2*es[i]+1, 2*es[i+1])
                if xs:
                    c = max(xs, key=lambda x:(base[x][0], -x))
                    versions.append((c, base[c][0]))
                    U.update((c, xs[0], xs[-1]))
            for x in E:
                for t in range(begin, w.b+1):
                    if x in self.snapshots[t]:
                        versions.append((x,self.snapshots[t][x][0]))
            fixed = [x for x in sorted(base) if x not in E]
            for x, h in versions:
                y = next((y for y in fixed if y>x and base[y][0]>h),None)
                if y is not None:
                    U.add(y)
            for cut in w.opened:
                if cut not in (LEFT,RIGHT):
                    assert cut//2 in U, (w.a,w.b,E,U,cut)
            self.stats["windows_U_checked"] += 1
            self.stats["semantic_cuts_checked"] += len(w.opened)

class Window:
    def __init__(self, run, a, b, parent):
        self.run, self.a, self.b, self.parent = run,a,b,parent
        self.snap = run.snapshots[a]
        self.cache, self.fetched = {}, set()
        self.opened = {LEFT, RIGHT}
        self.segments = []
        run.windows.append(self)
        if parent is None:
            return
        # Only positions actually assigned in the completed previous sibling.
        edits = {e[1] for e in run.events[parent.a:a] if e[0] == "update"}
        cuts = sorted({LEFT,RIGHT} | {y for x in edits for y in (2*x,2*x+1)})
        for l,r in zip(cuts,cuts[1:]):
            direct = r == l+1 and l%2==0 and l//2 in edits
            atom = (l,r,direct)
            word = records(self.snap,l,r) if direct else self.fetch(l,r)
            self.segments.append((l,r,word,atom))
            self.opened.update((l,r))

    def fetch(self,l,r):
        if l>=r:
            return []
        # Parent semantic alignment BEFORE retrieving historical source word.
        self.parent.open(l)
        self.parent.open(r)
        ans=[x for x in self.parent.suffix(l) if 2*x<r]
        assert ans == records(self.snap,l,r)
        for x in ans:
            assert x not in self.fetched, (self.a,self.b,x,"record fetched twice")
            self.fetched.add(x)
        self.run.stats["source_extractions"] += 1
        self.run.stats["fresh_records"] += len(ans)
        return ans

    def open(self,p):
        if not self.parent or p in self.opened:
            self.opened.add(p)
            return
        self.opened.add(p)
        i=next(i for i,(l,r,_,_) in enumerate(self.segments) if l<p<r)
        l,r,old,atom=self.segments[i]
        assert not atom[2], "native singleton cut internally"
        L=[x for x in old if 2*x<p]
        R=[x for x in old if 2*x>=p]
        end=2*R[0] if R else r
        # If old left word is empty, the old right word is already exact:
        # do not perform meaningless source recovery.
        if L:
            R=self.fetch(p,end)+R
        assert L==records(self.snap,l,p)
        assert R==records(self.snap,p,r)
        self.segments[i:i+1]=[(l,p,L,atom),(p,r,R,atom)]
        self.run.stats["new_semantic_cuts"]+=1

    def suffix(self,l):
        if l==RIGHT:
            return []
        if l in self.cache:
            return self.cache[l]
        if not self.parent:
            self.opened.add(l)
            ans=records(self.snap,l,RIGHT) # dense static NGE chain in fast proof
            self.cache[l]=ans
            return ans
        self.open(l)
        _,end,V,atom=next(s for s in self.segments if s[0]==l)
        al,ar,direct=atom
        z=None
        if not V:
            if not direct:
                first=self.parent.suffix(l)
                if first and 2*first[0]<ar:
                    z=first[0]
            if z is None:
                z=next(iter(points(self.snap,ar,RIGHT)),None)
        else:
            c=V[-1]
            h=self.snap[c][0]
            # Crucial: direct next semantic prefix-record boundary test.
            # Calling the parent on a non-V clipped segment winner instead
            # can introduce a coordinate outside the uniform support U.
            if end%2==0 and end//2 in self.snap and self.snap[end//2][0]>h:
                z=end//2
            elif not direct:
                par=self.parent.suffix(2*c)
                if len(par)>1 and 2*par[1]<ar:
                    z=par[1]
            if z is None:
                # Actual native router uses sparse geometry. Transparent scan
                # here on the frozen oracle snapshot checks its required answer.
                z=next((x for x in points(self.snap,ar,RIGHT) if self.snap[x][0]>h),None)
        assert z is None or 2*z>l
        ans=V+(self.suffix(2*z) if z is not None else [])
        assert ans==records(self.snap,l,RIGHT),(self.a,self.b,l,V,z,ans)
        self.cache[l]=ans
        self.run.stats["suffix_caches_checked"]+=1
        return ans

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--runs",type=int,default=500)
    ap.add_argument("--seed",type=int,default=20261231)
    args=ap.parse_args()
    rng=Random(args.seed)
    for variable in (False,True):
        stats=Counter()
        for _ in range(args.runs):
            run=Run(rng,rng.randrange(6,16),16,variable)
            run.visit(Window(run,0,16,None))
            run.check_uniform_support()
            stats.update(run.stats)
        print("variable-coordinate" if variable else "fixed-slot",
              dict(sorted(stats.items())), "PASS")
    print("Semantic/oracle test; no asymptotic time claim from these scans.")

if __name__=="__main__":
    main()
