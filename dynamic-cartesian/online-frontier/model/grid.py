"""Explicit, deliberately slow, max-heap E/T compiler for small instances.
None denotes a vacant slot. Positive priorities are in [1,universe].
Each colour has its own increasing point identifiers, ordered near-to-far.
"""
from dataclasses import dataclass
from test_episode import arcs,rows,trace,verify
from episode import Star,repair
from operator import add

def power(n):
    return 1 << (max(2,n)-1).bit_length()

@dataclass
class Piece:
    word: tuple
    start: int
    tag: tuple

class Grid:
    def __init__(self, a, universe=None):
        self.a = list(a)+[None]*(power(len(a))-len(a))
        a = self.a
        self.n = n = len(a)
        self.m = m = universe or power(max((v or 0 for v in a),default=0))
        assert m == power(m)
        self.hp,self.hv = n.bit_length()-1,m.bit_length()-1
        assert all(v is None or 1<=v<=m for v in a)
        assert len(set(a)-{None}) == sum(v is not None for v in a)
        self.words = {}
        self.pieces = [{},{}]
        self.events = []
        self.ends = [dict(),dict()]
        self.active = [[],[]]
        self.cuts = {}
        self.labels = {}
        self.tmax = 8*(self.hp+self.hv)
        for side in range(2):
            ev = [[] for _ in range(1+self.tmax)]
            self.events.append(ev)
            self.compile(side)
        self.build_words()

    def coord(self,c,i):
        return i if c else self.n-1-i

    def compile(self,c):
        n,a = self.n,self.a
        at = lambda i:self.coord(c,i)
        key = lambda i:a[at(i)]
        def maximum(w):
            return max(map(key,w),default=0)
        def records(w):
            z = []
            for x in w:
                if not z or key(x)>key(z[-1]): z.append(x)
            return tuple(z)
        def low(w):
            k = 0
            for x in w:
                if key(x)>mid: break
                k = max(k,key(x))
            return k
        def cut(t,x,y):
            if x and y: self.events[c][base+t].append((False,(x[-1],y[0])))
        def glue(t,x,y):
            if x and y: self.events[c][base+t].append((True,(x[-1],y[0])))
        for h in range(1,self.hv+1):
            width = 1<<h
            for lo in range(0,self.m,width):
                mid = lo+width//2
                # identifiers increase away from the seam on the focal side
                points = [i for i in range(n) if key(i) and lo<key(i)<=lo+width]
                if not points: continue
                D = lambda w: tuple(i for i in w if key(i)<=mid)
                H = lambda w: tuple(i for i in w if key(i)>mid)
                def T(w):
                    s = records(w)
                    return tuple(i for i in records(D(w)) if i not in s)
                def E(l,r):
                    t = maximum(r)
                    return tuple(i for i in records(l) if key(i)<t)
                base = 8*(h-1)
                sd,sh = records(D(points)),records(H(points))
                keep = tuple(i for i in sd if key(i)<=low(points))
                cut(1,keep,T(points))
                glue(7,keep,sh)
                assert sd==keep+T(points) and records(points)==keep+sh
                for j in range(1,self.hp+1):
                    w = n>>(j-1)
                    base = 8*(j+h-1)
                    for start in range(0,n,w):
                        g = start+w//2
                        A = [i for i in points if start<=at(i)<g]
                        B = [i for i in points if g<=at(i)<start+w]
                        l,r = (B,A[::-1]) if c else (A,B[::-1])
                        if not (l and r): continue
                        whole = r[::-1]+l
                        a0,b0 = low(l),low(r)
                        d = min(a0,b0)
                        tag = (g,h,lo)
                        assert self.cuts.setdefault(tag,d)==d
                        ed,eh = E(D(l),D(r)),E(H(l),H(r))
                        L = tuple(i for i in ed if key(i)<=d)
                        M = tuple(i for i in ed if d<key(i)<=a0)
                        N = tuple(i for i in ed if key(i)>a0)
                        t = T(whole)
                        U = tuple(i for i in t if i in r)
                        V = tuple(i for i in t if i in l and key(i)<=a0)
                        W = tuple(i for i in t if i in l and key(i)>a0)
                        P = M+V
                        assert ed==L+M+N and t==U+V+W
                        assert U==T(r[::-1]) and N+W==T(l)
                        assert E(l,r)==L+P+eh
                        cut(1,L,M+N)
                        cut(2,M,N)
                        cut(3,U,V+W)
                        cut(4,V,W)
                        glue(5,M,V)
                        glue(6,N,W)
                        glue(7,L,P)
                        glue(8,L+P,eh)
                        for x in M+N:
                            self.ends[c].setdefault((g,x),[]).append(base+1)
                        if P: self.pieces[c][tag]=Piece(P,base+5,tag)
                        ids = tuple(at(i) for i in E(l,r))
                        self.words.setdefault(tag,[]).extend(ids)

    def build_words(self):
        for tag in self.words:
            self.words[tag] = tuple(sorted(self.words[tag],key=self.a.__getitem__))
        for g,h,lo in self.words:
            tag = (g,h,lo)
            d = self.cuts[tag]
            w = 1<<(h-1)
            left = self.words.get((g,h-1,lo),())
            right = self.words.get((g,h-1,lo+w),())
            pp = [tuple(self.coord(c,i) for i in ps[tag].word)
                  for c,ps in enumerate(self.pieces) if tag in ps]
            assert len(pp)<=1
            P = pp[0] if pp else ()
            assert self.words[tag]==tuple(i for i in left if self.a[i]<=d)+P+right
        def visit(g,h,lo,marks,limit):
            tag = (g,h,lo)
            if tag not in self.words:
                assert not marks
                return
            d = self.cuts[tag]
            mid = lo+(1<<(h-1))
            self.labels[tag] = marks
            lower = {v for v in marks if v<=d}
            if d: lower.add(d)
            visit(g,h-1,lo,lower,min(d,limit))
            visit(g,h-1,mid,{v for v in marks if v>mid},limit)
            for c,ps in enumerate(self.pieces):
                if tag not in ps: continue
                p = ps[tag]
                vals = [self.a[self.coord(c,i)] for i in p.word]
                stops = [j+1 for j,v in enumerate(vals) if v in marks or j+1==len(vals)]
                p.fragments = [p.word[i:j] for i,j in zip([0]+stops,stops)]
                live = tuple(x for x,v in zip(p.word,vals) if v<=limit)
                if live:
                    assert live == p.fragments[0]
                    self.active[c].append((p.start,live))
        for g in range(1,self.n):
            visit(g,self.hv,0,set(),self.m)

    def schedule(self,c):
        s = [set()]
        for entry in self.events[c][1:]:
            a = s[-1].copy()
            for joining,e in entry:
                assert (e in a)!=joining and e[0]<e[1]
                a.symmetric_difference_update([e])
            s.append(a)
        return s+s[-2::-1]

    def requirements(self,c):
        req = [[] for i in self.a]
        for p in self.pieces[c].values():
            g = p.tag[0]
            for w in p.fragments:
                for x in w:
                    u = min((t for t in self.ends[c].get((g,x),[]) if t>p.start),
                            default=self.tmax)
                    req[x].append((p.start,u,w))
        for v in req:
            v.sort()
            assert all(a[1]<b[0] for a,b in zip(v,v[1:]))
        return req

    def check(self,c,cache=None):
        sc = self.schedule(c)
        wires = rows(self.n,sc,set())
        fragments = 0
        for x,r in enumerate(self.requirements(c)):
            for l,h,w in r:
                a = wires[l][x]
                common = tuple(i for i in a if all(i in wires[t][x] for t in range(l,h+1)))
                assert w==common,(self.a,c,x,r,w,common)
                fragments += 1
        for t,w in self.active[c]:
            common = set.intersection(*sc[t:self.tmax+1])
            got = rows(self.n,[common],set())[0][w[0]]
            assert got==w,(self.a,w,got)
        if cache is not None:
            weights = [(i,) for i in range(self.n)]
            stars = verify(wires,cache,weights)
            for x,q in enumerate(self.requirements(c)):
                got = stars[x].slices(cache,(x,),((l,h) for l,h,w in q),(),add)
                assert list(got)==[w for l,h,w in q]
        return fragments

def migrate(n,old,new,table):
    """Actual episode slot changes. Slow oracle supplies the two endpoint traces."""
    diffs = set().union(*(a^b for a,b in zip(old,new)))
    missing = set()
    val = [(i,) for i in range(n)]
    oldw = rows(n,old,missing)
    for sc,order,adding in [(old,sorted(diffs),False),(new,sorted(diffs,reverse=True),True)]:
        for u,v in order:
            missing.symmetric_difference_update([(u,v)])
            neww = rows(n,sc,missing)
            if any((u,v) in a for a in sc):
                before = [Star(trace(oldw,x)) for x in (u,v)]
                after  = [Star(trace(neww,x)) for x in (u,v)]
                repair(table,u,v,before,after,val,(),add,adding)
            oldw = neww
    return len(diffs)
