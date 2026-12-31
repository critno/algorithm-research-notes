"""Exact semantic tests for COMBINED-0589.md. Additional alternate-design regressions are retained; they are not needed for the stated combined bound.

Run with python3 -B test_patch.py. Imports the original reference test next
door. Dictionary copies, batch matrix products and scans stand in for
persistent roots, resumed FMM and indexed scans. No timing claim.
"""
from pathlib import Path
from itertools import product
from collections import Counter
from math import sqrt
from random import Random
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from test_ports import GlobalPorts, Epoch, AKEYS, BKEYS, CKEYS, add, mm, row, col, triple, xtype

seed = 821031
rng = Random(seed)
coverage = Counter()
stats = Counter()


def value(D, i, j):
    return D.get((i,j), 0)


def plus(*tables):
    out = {}
    for tab in tables:
        for e, w in tab.items():
            add(out, e, w)
    return out


def aggregate(log):
    out = {}
    for p,q,s in log:
        add(out, (p,q), s)
    return out


def remove(A,B):
    out = A.copy()
    for e,w in B.items():
        add(out,e,-w)
    return out


def cube(A,B,C):
    return mm(mm(A,B),C)


class Patched(Epoch):
    def __init__(self,G,T,H):
        # The reference constructor computes the old full HH/DD tables too.
        # Discard them; the replacement query can only access rebuilt tables.
        super().__init__(G,T,H)
        self.oldhh = None
        self.Q = max(1,T//H)
        self.big = {u for u in range(self.n) if len(row(self.old[0],u)) > self.Q}
        for (a,b) in self.DD:
            if a[0] == 0:
                ma = {e:w for e,w in self.A[a].items() if e[0] in self.big and e[1] in self.dx}
                mb = {e:w for e,w in self.B[b].items() if e[0] in self.dx and e[1] in self.dy}
                self.DD[a,b] = mm(ma,mb)
        a,b,c = (0,'H','L'),(0,'L','L'),(0,'L','H')
        A,B,C = self.A[a],self.B[b],self.C[c]
        X = {p for p in range(self.n) if len(col(A,p)) > self.Q}
        Y = {q for q in range(self.n) if len(row(C,q)) > self.Q}
        left = {e:w for e,w in A.items() if e[1] in X}
        wedge = {}
        for p,v in product(X,self.chi):
            add(wedge,(p,v),self.G.WQ.get(('L',p,v),0))
        Z1 = mm(left,wedge)
        partial, Z3 = {}, {}
        for (p,q),w in B.items():
            if p in X:
                continue
            for u,t in col(A,p):
                if q in Y:
                    add(partial,(u,q),t*w)
                else:
                    for v,z in row(C,q):
                        add(Z3,(u,v),t*w*z)
        Z2 = mm(partial,{e:w for e,w in C.items() if e[0] in Y})
        for key,D in zip(('largeX','smallX-largeY','small-small'),(Z1,Z2,Z3)):
            stats[key] += sum(D.values())
        self.frozen = plus(Z1,Z2,Z3)
        assert self.frozen == cube(A,B,C)
        stats['snapshots'] += 1

    def query(self,u,v):
        z = self.warm.query(u,v)
        for a,b,c in product(AKEYS,BKEYS,CKEYS):
            ijk = (a[0],b[0],c[0])
            if ijk == (0,1,0):
                continue
            if not a[0] and ((u in self.ahi)!=(a[1]=='H')):
                continue
            if not c[0] and ((v in self.chi)!=(c[2]=='H')):
                continue
            A,B,C = self.A[a],self.B[b],self.C[c]
            if not A or not B or not C:
                continue
            x,y = xtype(a[2],b[1]),xtype(b[2],c[1])
            X = self.rx if x=='R' else self.dx
            Y = self.ry if y=='R' else self.dy
            if x!='L' and y!='L':
                if 'R' in (x,y):
                    key = 'two-nonlight-R'
                    t = sum(value(A,u,p)*value(B,p,q)*value(C,q,v) for p in X for q in Y)
                elif not a[0] and u not in self.big:
                    assert not b[0]
                    key = 'DD-small-newC' if c[0] else 'DD-small-oldC'
                    t = sum(w*value(B,p,q)*value(C,q,v) for p,w in row(A,u) if p in X for q in Y)
                else:
                    assert not b[0]
                    key = 'DD-newA' if a[0] else 'DD-large'
                    t = sum(value(self.DD[a,b],u,q)*value(C,q,v) for q in Y)
            elif x!='L':
                key='X-nonlight'
                t=sum(value(A,u,p)*self.wq(b,c,p,v) for p in X)
            elif y!='L':
                key='Y-nonlight'
                t=sum(self.wp(a,b,u,q)*value(C,q,v) for q in Y)
            elif a[1]=='L':
                key='LL-left'
                t=sum(w*self.wq(b,c,p,v) for p,w in row(A,u))
            elif c[2]=='L':
                key='LL-right'
                t=sum(self.wp(a,b,u,q)*w for q,w in col(C,v))
            elif ijk==(0,0,0):
                key='LL-HH-frozen'
                t=value(self.frozen,u,v)
            else:
                key='LL-HH-mixed'
                t=value(self.HH[a,b,c],u,v)
            if t:
                coverage[key]+=1
                if ijk==(0,0,0) and u in self.ahi and v in self.chi and (x!='L' or y!='L'):
                    coverage['old-HH-nonlight'] += 1
            z += t
        return z


def check_short():
    n = 10
    for trial in range(24):
        T = 3+trial%3
        H = T if trial%2 else 2
        G = GlobalPorts(n,3+trial%6)
        edges = [(k,u,v) for k,u,v in product(range(3),range(n),range(n))
                 if rng.random() < (.12 if k==0 and u<3 else .60)]
        rng.shuffle(edges)
        for k,u,v in edges:
            G.edit(k,u,v,1)
        G.check()
        current = Patched(G,T,H)
        private = None
        log = []
        seen = set()
        for j in range(64):
            if j==20:
                private = Patched(G,T,H)
            k = rng.choice((0,1,1,1,2))
            p,q = (rng.randrange(n) if rng.random()<.65 else 0 for _ in range(2))
            s = -1 if (p,q) in G.edge[k] else 1
            stats['repeats'] += (k,p,q) in seen
            stats['negative'] += s<0
            stats['updates'] += 1
            seen.add((k,p,q))
            G.edit(k,p,q,s)
            current.edit(k,p,q,s)
            if private:
                log.append((k,p,q,s))
                if j>=32:
                    for _ in range(2):
                        private.edit(*log.pop(0))
                if j==43:
                    assert not log
                    current,private = private,None
            A,B,C = [{e:1 for e in E} for E in G.edge]
            for u,v in [(rng.randrange(n),rng.randrange(n)),(j%3,rng.randrange(n)),(0,0)]:
                z = current.query(u,v)
                assert z == triple(A,B,C,u,v), (trial,j,u,v,z,triple(A,B,C,u,v))
                stats['queries'] += 1
            if j%16==0:
                G.check()
        stats['promotions'] += G.promotions
    assert all(stats[k] for k in ('largeX','smallX-largeY','small-small'))
    assert all(coverage[k] for k in ('old-HH-nonlight','LL-HH-frozen','LL-HH-mixed',
                                    'DD-small-oldC','DD-small-newC','DD-newA','DD-large'))


def numeric():
    x = .589
    a,h = 1-x/2,1-x
    assert 3.250035*h < 4*x-1
    assert x+1.371339*h < 2*x
    assert a+h+h*h/(4*a) < 2*x
    assert (3.250035+1)/(3.250035+4) < (5-sqrt(7))/4 < x
    print("x=.589 frozen FMM %.12f < %.12f, warmup DD %.12f < %.12f" %
          (3.250035*h,4*x-1,a+h+h*h/(4*a),2*x))
    for x,k,d in [(.5655,.800,.1826),(.560,.775,None)]:
        h,rho = 1-x,k-x
        longdim = 1-d if d else k
        assert 1.5*h <= longdim <= 2*h
        assert 1.428427*h+.910804*longdim < k+x
        if d:
            assert 1+2*d < k+x
        assert 1-x/2+1.371339*h < k+x
        assert 1+.371339*rho < 2*x and 2*rho <= x
        assert rho <= .6*h
        assert rho+2.042776*h+.49575*max(rho-.5*h,0) < 2*x
    print('Long-phase numerical inequalities OK for non-010 modules')

def check_buffer(pair=False):
    # Alternate signed edits across block boundaries. For the RD product
    # store suffix P times B and contract with an external C at query time.
    n,L = 6,5
    fixed = {(u,v):1 for u,v in product(range(n),repeat=2) if rng.random()<.5}
    identity = {(u,u):1 for u in range(n)}
    A,B,C = {},{},identity if pair else {}
    oldA,oldC = {},{}
    public,shadow = {},{}
    pending,current = [],[]
    todo = []
    fullA,pre = {},[]
    counts = Counter()
    for i in range(600):
        k = rng.choice((0,0,1,1,1,3 if pair else 2))
        u,v = (rng.randrange(n) if rng.random()<.65 else 0 for _ in range(2))
        s = rng.choice((-1,1))
        if k==0:
            add(fullA,(u,v),s)
            counts[u]+=1
            if pair and counts[u]<=2:
                pre.append((u,v,s))
                k=3
        step = {(u,v):s}
        front = aggregate(current)
        if k==0:
            delta = mm(step,remove(mm(B,C),mm(front,C)))
            add(A,(u,v),s)
        elif k==2:
            delta = mm(remove(mm(A,B),mm(A,front)),step)
            add(C,(u,v),s)
        elif k==1:
            delta = {}
            add(B,(u,v),s)
            current.append((u,v,s))
        else:
            delta = {}
        public,shadow = plus(public,delta),plus(shadow,delta)
        remaining = L-i%L
        for _ in range((len(todo)+remaining-1)//remaining):
            e,w = todo.pop()
            add(shadow,e,w)
        if remaining==1:
            assert not todo
            assert shadow==cube(A,remove(B,aggregate(current)),C)
            public = shadow.copy()
            pending,current = current,[]
            oldA,oldC = A.copy(),C.copy()
            todo = list(cube(oldA,aggregate(pending),oldC).items())
            rng.shuffle(todo)
            stats['commits_pair' if pair else 'commits_triple'] += 1
        assert public == remove(cube(A,remove(B,aggregate(current)),C),
                                cube(oldA,aggregate(pending),oldC))
        for u,v in product(range(n),repeat=2):
            if pair:
                z = sum(a*value(fixed,q,v) for q,a in row(public,u))
                z += sum(s*value(B,p,q)*value(fixed,q,v) for t,p,s in pre if t==u for q in range(n))
            else:
                z = value(public,u,v)
            for log,X,Y in ((pending,oldA,oldC),(current,A,C)):
                z += sum(s*value(X,u,p)*value(fixed if pair else Y,q,v) for p,q,s in log)
            assert z == triple(fullA,B,fixed if pair else C,u,v)
            stats['pair_queries' if pair else 'triple_queries']+=1
    # A deterministic disappearance: the public correction survives an empty row.
    X,Y,Z = ({(0,0):1},)*3
    correction=remove(cube({},Y,Z),cube(X,Y,Z))
    assert correction=={(0,0):-1} and plus(correction,cube(X,Y,Z))=={}


class FourEnds(GlobalPorts):
    @staticmethod
    def ports(k,x,y):
        return [((k,x)),((k+1,y))]
    def addtag(self,*unused):
        pass
    def projection(self):
        return tuple({e:1 for e,t in self.edge[k].items() if tuple(t)==tag}
                     for k,tag in enumerate((('H','L'),('L','L'),('L','H'))))


def settle(anchor,events):
    A,B,C,Z = (t.copy() for t in anchor)
    journal = []
    for k,p,q,s in events:
        change = {(p,q):s}
        if k==0:
            Z=plus(Z,mm(change,mm(B,C)))
            add(A,(p,q),s)
        elif k==2:
            Z=plus(Z,mm(mm(A,B),change))
            add(C,(p,q),s)
        else:
            journal.append((p,q,s))
    assert Z == cube(A,B,C)
    diff=aggregate(journal)
    Z=plus(Z,cube(A,diff,C))
    return A,plus(B,diff),C,Z


def check_anchor():
    for trial in range(8):
        n,L=9,7
        service=FourEnds(n,3)
        anchor=({},{},{},{})
        pending,tail=[],[]
        snapshots=[]
        start=[(0,0,p) for p in range(4)]+[(1,3,3)]+[(2,q,0) for q in range(4)]
        for i in range(180):
            k=rng.choice((0,1,1,2))
            p,q=rng.randrange(n),rng.randrange(n)
            if i<len(start):
                k,p,q=start[i]
            elif rng.random()<.7:
                if k==0: p=rng.randrange(2)
                if k==2: q=rng.randrange(2)
            before=service.projection()
            service.edit(k,p,q,-1 if (p,q) in service.edge[k] else 1)
            after=service.projection()
            for j in range(3):
                for (a,b),s in remove(after[j],before[j]).items():
                    tail.append((j,a,b,s))
            if i%L==L-1:
                anchor=settle(anchor,pending)
                pending,tail=tail,[]
            snapshots.append((anchor,pending+tail,after))
        stats['anchor_promotions']+=service.promotions
        # Query retained immutable snapshots out of chronological order.
        rng.shuffle(snapshots)
        for root,events,expected in snapshots:
            actual=settle(root,events)
            assert actual[:3]==expected
            assert actual[3]==cube(*expected)
            stats['anchor_snapshots']+=1
            stats['anchor_nonzero']+=bool(actual[3])
    assert stats['anchor_nonzero']>0


if __name__=='__main__':
    print('seed',seed)
    numeric()
    check_short()
    print('Short patch exact tests OK',dict(stats))
    print('Nonzero route counts',dict(coverage))
    stats.clear()
    check_buffer()
    check_buffer(pair=True)
    check_anchor()
    print('Optional long-phase lemma tests OK',dict(stats))
