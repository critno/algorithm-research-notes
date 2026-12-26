"""Small max-heap online model. Rebuilds geometry at every edit."""
from grid import Grid,migrate,power
from dyadic import Dyadic,cut_schedule
from test_episode import trace,rows
from episode import Star
from compact import Compact
from operator import add
import sys

class Height:
    empty = 0
    @staticmethod
    def node(item,l,r): return 1+max(l,r)

class LiteralTree:
    empty = ()
    @staticmethod
    def node(item,l,r): return item,l,r

def oracle(a,l,r,dp):
    if l>r: return dp.empty
    x = max(range(l,r+1),key=a.__getitem__)
    return dp.node(x,oracle(a,l,x-1,dp),oracle(a,x+1,r,dp))

def compile_fragments(g,c,mode,table,old):
    frags = {}
    if mode=='dyadic':
        ds = Dyadic(g.n,cut_schedule(g,c))
        for p in g.pieces[c].values():
            for w in p.fragments:
                frags[p.start,w[0]] = ds.layers[3*p.start+1,3*p.start+2][1][w[0]]
    elif mode=='episode':
        sc = g.schedule(c)
        if old is None: old = [set() for _ in sc]
        migrate(g.n,old,sc,table)
        data = rows(g.n,sc,set())
        for x,q in enumerate(g.requirements(c)):
            if not q: continue
            star = Star(trace(data,x))
            words = star.slices(table,(x,),[(l,h) for l,h,w in q],(),add)
            for (l,h,w),word in zip(q,words):
                assert w==word
                if x==w[0]: frags[l,x] = word
    else: raise ValueError(mode)
    ans = {}
    for tag,p in g.pieces[c].items():
        out = sum((frags[p.start,w[0]] for w in p.fragments),())
        assert out==p.word
        ans[tag] = tuple(g.coord(c,x) for x in out)
    return ans

class Online:
    def __init__(self,a,dp=Height,mode='episode'):
        self.a = list(a)
        self.dp,self.mode = dp,mode
        self.tables = None
        self.g = None
        self.rebuild()

    def edit(self,p,x):
        self.a[p] = x
        self.rebuild()

    def rebuild(self):
        a,dp = self.a,self.dp
        if len(set(a))!=len(a) or not a:
            raise ValueError('distinct priorities and n >= 1 required')
        rank = {x:i+1 for i,x in enumerate(sorted(a))}
        grid = Grid([rank[x] for x in a],power(len(a)))
        if self.tables is None: self.tables = [Compact(grid.n,grid.tmax*2) for _ in range(2)]
        P = {}
        for c in range(2):
            old = self.g.schedule(c) if self.g else None
            P.update(compile_fragments(grid,c,self.mode,self.tables[c],old))
        self.g = grid
        words = {}
        for tag in sorted(grid.words,key=lambda t:t[1]):
            g,h,z = tag
            l = words.get((g,h-1,z),())
            r = words.get((g,h-1,z+2**(h-1)),())
            d = grid.cuts[tag]
            words[tag] = tuple(i for i in l if grid.a[i]<=d)+P.get(tag,())+r
            assert words[tag]==grid.words[tag]
        self.C,self.off = {},{}
        for width_log in range(1,grid.hp+1):
            w = 2**width_log
            for start in range(0,len(a),w):
                g = start+w//2
                if g>=len(a): continue
                seq = self.C[g] = words[g,grid.hv,0]
                self.off[seq[-1]] = self.fold(seq[:-1],g)

    def fold(self,seq,g,override=None):
        t = self.dp.empty
        for x in seq:
            k = override[x] if override and x in override else self.off[x]
            t = self.dp.node(x,k,t) if x<g else self.dp.node(x,t,k)
        return t

    def query(self,l,r,gl=False,gr=False):
        i,j = l+gl,r-gr
        if i>j: return self.dp.empty
        if i==j: return self.dp.node(i,self.dp.empty,self.dp.empty)
        a = self.a
        # Scans instead of the theoretical biased indexes.
        b = (l^r).bit_length()-1
        g = ((l>>(b+1))<<(b+1))+(1<<b)
        roots,correct = [],{}
        if i<g:
            x = max(range(i,g),key=a.__getitem__)
            roots.append(x)
            correct[x] = self.off[x] if gl else self.query(l,x,False,True)
        if j>=g:
            y = max(range(g,j+1),key=a.__getitem__)
            roots.append(y)
            correct[y] = self.off[y] if gr else self.query(y,r,True,False)
        roots.sort(key=a.__getitem__)
        hi = roots[-1]
        seq = []
        if len(roots)==2:
            lo = roots[0]
            seq = [x for x in self.C[g] if a[x]<a[lo]]+[lo]
        order = range(g-1,i-1,-1) if hi<g else range(g,j+1)
        record = None
        for x in order:
            if x==hi: break
            if record is None or a[x]>a[record]:
                record = x
                if len(roots)==1 or a[x]>a[lo]: seq.append(x)
        return self.fold(seq+[hi],g,correct)

if __name__=='__main__':
    mode = sys.argv[1].removeprefix('--') if len(sys.argv)>1 else 'episode'
    n,q = map(int,input().split())
    a = list(map(int,input().split()))
    assert n==len(a)
    ds = Online(a,Height,mode)
    for _ in range(q):
        op,p,v = map(int,input().split())
        if op==1: ds.edit(p-1,v)
        else: print(ds.query(p-1,v-1),flush=True)
