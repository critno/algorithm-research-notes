"""Two nested levels of independent rebracketings. Explicit test oracle.
Uses Grid's checking methods with arithmetic intervals replacing dyadic labels.
Every colour has its own ID order, increasing from the seam outward.
"""
from grid import Grid,Piece,power,arcs,rows,trace,Star

def rules(trees,limits,rank):
    out = []
    def walk(t,owner=None,floor=0):
        if isinstance(t,int): return t-1,t,0
        if isinstance(t,str):
            old,new,bins,level = trees[t]
            return walk(new if rank<limits[t] else old,t,level)
        i,j,a = walk(t[0],owner,floor)
        k,l,b = walk(t[1],owner,floor)
        assert j==k
        h = 1+max(a,b,floor)
        out.append((i,j,l,h,owner))
        return i,l,h
    walk('root')
    return out

class Frontier(Grid):
    def __init__(self,a,trees,limits):
        self.a = list(a)+[None]*(power(len(a))-len(a))
        self.n = n = len(self.a)
        self.hp = n.bit_length()-1
        self.m = trees['root'][2][-1]
        assert all(v is None or 1<=v<=self.m for v in a)
        assert len(set(a)-{None})==sum(v is not None for v in a)
        self.trees = trees
        self.boxes = [(0,0,n,-1)]
        def rec(d,l,r,parent):
            if r-l==1: return
            j = len(self.boxes)
            self.boxes.append((d,l,r,parent))
            rec(d+1,l,(l+r)//2,j)
            rec(d+1,(l+r)//2,r,j)
        rec(1,0,n,0)
        self.rule = [rules(trees,limits,i) for i in range(n)]
        self.words,self.labels,self.cuts = {},{},{}
        self.pieces,self.ends,self.active = [{},{}],[{},{}],[[],[]]
        # For these test patterns the total value height is at most six.
        self.stride = 80
        self.tmax = self.stride*(self.hp+1)
        self.events = [[[] for _ in range(self.tmax+1)] for c in range(2)]
        self.ports = [[],[]]
        self.adapters = self.ops = 0
        for c in (0,1): self.compile(c)
        self.build_words()

    def adapt(self,c,left,right,owner,src,dst,t):
        a = [self.a[self.coord(c,i)] for i in range(self.n)]
        def records(seq):
            w = []
            for x in seq:
                if not w or a[x]>a[w[-1]]: w.append(x)
            return tuple(w)
        def bundle(rules):
            result = []
            for lo,mid,hi,_,job in rules:
                if job!=owner: continue
                pts = [i for i in range(self.n) if left<=self.coord(c,i)<right
                       and a[i] and lo<a[i]<=hi]
                s = records(pts)
                w = tuple(x for x in records(i for i in pts if a[i]<=mid) if x not in s)
                if w: result.append(w)
            return result
        p,q = bundle(src),bundle(dst)
        def owners(parts):
            who = {x:i for i,w in enumerate(parts) for x in w}
            assert len(who)==sum(map(len,parts))
            return who
        ip,iq = owners(p),owners(q)
        assert ip.keys()==iq.keys()
        bins = self.trees[owner][2]
        def atom(x): return next(j for j,b in enumerate(bins) if a[x]<=b)
        def refine(words):
            pieces = {}
            for w in words:
                for x in w:
                    pieces.setdefault((ip[x],iq[x],atom(x)),[]).append(x)
            for w in words:
                for part in pieces.values():
                    if part[0] in w:
                        j = w.index(part[0])
                        assert tuple(part)==w[j:j+len(part)]
            return pieces
        p1,q1 = refine(p),refine(q)
        assert p1==q1
        common = {e for w in p1.values() for e in arcs(w)}
        work = 0
        for join,parts in ((False,p),(True,q)):
            for w in parts:
                for e in sorted(arcs(w)-common):
                    work += 1
                    self.events[c][t+work].append((join,e))
        assert work<=6
        self.adapters += 1
        self.ops += work
        self.ports[c].extend((t,w) for w in p)
        self.ports[c].extend((t+work,w) for w in q)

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
        for rank,(depth,start,end,parent) in enumerate(self.boxes):
            basepos = depth*self.stride
            shapes = self.rule[rank]
            if rank:
                for j,job in enumerate(self.trees):
                    src = self.rule[parent]
                    if [r for r in src if r[-1]==job]!=[r for r in shapes if r[-1]==job]:
                        self.adapt(c,start,end,job,src,shapes,basepos-32+6*j)
            for lo,mid,hi,h,job in shapes:
                assert h<=6
                base = basepos+8*(h-1)
                points = [i for i in range(n) if key(i) and lo<key(i)<=hi]
                D = lambda w: tuple(i for i in w if key(i)<=mid)
                H = lambda w: tuple(i for i in w if key(i)>mid)
                def T(w):
                    s = records(w)
                    return tuple(i for i in records(D(w)) if i not in s)
                def E(l,r):
                    t = maximum(r)
                    return tuple(i for i in records(l) if key(i)<t)
                if not rank:
                    sd,sh = records(D(points)),records(H(points))
                    keep = tuple(i for i in sd if key(i)<=low(points))
                    cut(1,keep,T(points))
                    glue(7,keep,sh)
                    assert sd==keep+T(points) and records(points)==keep+sh
                    continue
                g = (start+end)//2
                A = [i for i in points if start<=at(i)<g]
                B = [i for i in points if g<=at(i)<end]
                l,r = (B,A[::-1]) if c else (A,B[::-1])
                
                whole = r[::-1]+l
                a0,b0 = low(l),low(r)
                d = min(a0,b0)
                tag = (g,lo,hi)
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
                self.ports[c].extend((base,w) for w in (ed,eh,t) if w)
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
        for tag,word in self.words.items():
            self.words[tag] = tuple(sorted(word,key=self.a.__getitem__))
        limits = {}
        for rank,(_,l,r,_) in enumerate(self.boxes[1:],1):
            g = (l+r)//2
            for lo,mid,hi,_,_ in reversed(self.rule[rank]):
                tag = g,lo,hi
                d = self.cuts[tag]
                marks = self.labels.get(tag,set())
                assert marks<=set(self.a[x] for x in self.words[tag])
                lt,rt = (g,lo,mid),(g,mid,hi)
                self.labels[lt] = {v for v in marks if v<=d}|({d} if d else set())
                self.labels[rt] = {v for v in marks if v>mid}
                limit = limits.get(tag,self.m)
                limits[lt],limits[rt] = min(d,limit),limit
                P = ()
                for c in (0,1):
                    if tag not in self.pieces[c]: continue
                    assert not P
                    p = self.pieces[c][tag]
                    P = tuple(self.coord(c,x) for x in p.word)
                    stops = [j+1 for j,x in enumerate(P) if self.a[x] in marks or j+1==len(P)]
                    p.fragments = [p.word[i:j] for i,j in zip([0]+stops,stops)]
                    live = tuple(x for x in p.word if self.a[self.coord(c,x)]<=limit)
                    if live:
                        assert live==p.fragments[0]
                        self.active[c].append((p.start,live))
                assert self.words[tag]==tuple(x for x in self.words.get(lt,())
                    if self.a[x]<=d)+P+self.words.get(rt,())

    def inspect(self,c,cache=None):
        wires = rows(self.n,self.schedule(c),set())
        for t,w in self.ports[c]:
            assert w==wires[t][w[0]],(t,w,wires[t][w[0]])
        for p in self.pieces[c].values():
            x,t = p.word[0],p.start
            assert wires[t][x]==p.word
            u = min((j for j in self.ends[c].get((p.tag[0],x),[]) if j>t),
                    default=self.tmax)
            if cache is not None:
                # All groups live at t form one path. Group by capped death.
                tree = Star(trace(wires,x)).tree[1]
                i = tree.low[t]
                path = []
                while i:
                    path.append(tree.nodes[i])
                    i = tree.parent[i]
                direct = [(x,)]
                prev = u+1
                for group in reversed(path):
                    j = min(group.d,u+1)
                    assert j<=prev
                    if j!=prev: direct.append(())
                    direct[-1] += cache[group.read()]
                    prev = j
                assert direct==p.fragments,(p.word,direct,p.fragments)
        return self.check(c,cache)

