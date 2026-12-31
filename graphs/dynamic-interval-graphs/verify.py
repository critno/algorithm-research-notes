#!/usr/bin/env python3
"""Fixed-fence interval oracle, executable reference model.
Python 3.10+, standard library. Arrays, explicit ideal certificates and
exhaustive checks replace persistent AVL trees. This tests the algorithm's
logical decisions, NOT its asymptotic running time.
"""
from itertools import combinations_with_replacement
from collections import Counter, deque
from random import Random

stats = Counter()
SHUFFLE=False
RNG = Random(58139644)
BOT, TOP = -10**9, 10**9

def plus(n,p):
    return (n+p[0],p[1]) if p is not None else None

def order(p):
    return -p[0],p[1]

def jump(I,x):
    return max((r for r,l in I.items() if l<=x),default=BOT)

def slow(I,x,d):
    used=[]
    while x<d:
        r=jump(I,x)
        if r<=x:
            return None,used
        used.append(r)
        x=r
    return (len(used),x),used

def tokens(intervals):
    stride=3*(len(intervals)+1)
    return {r*stride+2*(len(intervals)+1)+i:l*stride+i
            for i,(l,r) in enumerate(intervals)}

def phi(D,H,K):
    return {(x,y) for x,y in zip(D,D[1:]) if H[x] and H[y]
            and H[x][0]==H[y][0] and H[x][1]<H[y][1]
            and any(H[x][1]<=z<=H[y][1] for z in K)}

class Node:
    def __init__(self,keys,d,I,X,base=None,old=None,removed=None):
        # X is the surviving batch. Rebuild wrappers even on unchanged
        # nodes in this test, but reuse H entries there.
        self.a,self.d,self.I,self.X=keys[0],d,I,X
        self.m=max(I,default=BOT)
        self.leaf=len(keys)==1
        self.K=set() if old is None else old.K.copy()
        self.H,self.mark,self.D,self.phi={},set(),[],set()
        self.seeds=set() if old is None else old.seeds.copy()
        self.seeds.update(X)
        self.q=0 if old is None else old.q+int(removed in old.I)
        if self.leaf:
            assert len(I)<=1
        else:
            if old is not None:
                k=keys.index(old.c)
            elif base is not None:
                k=keys.index(base.c)
            else:
                k=len(keys)//2
                if SHUFFLE and len(keys)>3:
                    k+=RNG.choice((-1,0,1))
            self.c=c=keys[k]
            L={r:l for r,l in I.items() if l<c}
            R={r:l for r,l in I.items() if l>=c}
            self.U=Node(keys[:k],c,L,X&L.keys(),base and base.U,
                        old and old.U,removed)
            self.V=Node(keys[k:],d,R,X&R.keys(),base and base.V,
                        old and old.V,removed)
            self.D=sorted(r for r in L if c<=r<d)
            self.K.update(self.V.K)
            self.seeds.update(z for z in self.U.K if z>=c)
        # K is only for assertions. Historical seeds include inactive ones.
        for z in self.seeds:
            p=slow(I,z,d)[0]
            if p:
                self.K.add(p[1])
        if self.leaf:
            assert len(self.K)<=len(self.seeds)+self.q
            return
        assert len(self.K)<=len(self.seeds)+self.q+len(self.V.K)
        self.cut=set()
        self.calls=0
        if self.D:
            if self.point(self.D[0],True) is None:
                self.H={x:None for x in self.D}
            elif old is None:
                self.fresh(0,len(self.D),base)
            else:
                dirty=old.point(removed) if removed in old.I else None
                i=0
                while i<len(self.D):
                    x=self.D[i]
                    if dirty and old.H[x][1]==dirty[1]:
                        j=i+1
                        while j<len(self.D) and old.H[self.D[j]]==old.H[x]:
                            j+=1
                        stats['dirty runs']+=1
                        self.fresh(i,j,base)
                        i=j
                    else:
                        self.H[x]=old.H[x]
                        if x in old.mark:
                            self.mark.add(x)
                        i+=1
        self.phi=phi(self.D,self.H,self.K)
        was=old.phi if old else set()
        assert len(was-self.phi)<=6
        assert self.cut<=self.phi-was
        assert len(self.phi)<=4*len(self.K)
        assert self.calls<=6+2*len(self.phi-was)
        stats['fresh visits']+=self.calls
        stats['adjacency splits']+=len(self.cut)
        for x in self.D:
            p,path=slow(I,x,d)
            assert p==self.H[x]==self.point(x)==self.point(x,True)
            if p and x in self.mark:
                assert p[1] in self.K
            if p and x not in self.mark:
                assert x not in X and X.isdisjoint(path)
                assert base is not None and base.H[x]==p
            stats['bridge rows']+=1

    def point(self,x,building=False):
        if x>=self.d:
            return (0,x)
        assert x>=self.a
        if self.leaf:
            return (1,self.m) if self.m>=self.d else None
        if x<self.c:
            assert not building
            p=self.U.point(x)
            if not p or p[1]>=self.d:
                return p
            return plus(p[0],self.H[p[1]])
        m=self.U.m
        if jump(self.V.I,x)>m:
            return self.V.point(x)
        if m<=x:
            return None
        if m>=self.d:
            return (1,m)
        if building:
            return plus(1,self.V.point(m))
        return plus(1,self.H[m])

    def fresh(self,i,j,base):
        self.calls+=1
        D=self.D
        a,b=D[i],D[j-1]
        p,q=self.point(a,True),self.point(b,True)
        assert p and q
        if p[0]!=q[0]:
            assert p[0]==q[0]+1
            t=next(t for t in range(i+1,j) if self.point(D[t],True)[0]==q[0])
            stats['count splits']+=1
        else:
            new=next((x for x in D[i:j] if x in self.X),None)
            w=self.point(new,True) if new is not None else self.wit(a,b,True)
            if not w:
                for x in D[i:j]:
                    self.H[x]=base.H[x]
                stats['clear spans']+=1
                return
            assert w[0]==p[0] and p[1]<=w[1]<=q[1] and w[1] in self.K
            if p==q:
                for x in D[i:j]:
                    self.mark.add(x)
                    self.H[x]=p
                stats['paint spans']+=1
                return
            z=w[1]
            t=next(t for t in range(i+1,j)
                   if self.point(D[t],True)[1]>=z+(z==p[1]))
            self.cut.add((D[t-1],D[t]))
        self.fresh(i,t,base)
        self.fresh(t,j,base)

    def wit(self,a,b,building=False):
        assert self.a<=a<=b<self.d and jump(self.I,a)>=b
        p=self.point(a,building)
        q=self.point(b,building)
        assert p and q
        w=self.search(a,b,building)
        if w:
            assert w[1] in self.K and w[1] in self.I
            assert order(p)<=order(w)<=order(q)
        else:
            for x in [a,b]+[l for l in self.I.values() if a<l<b]:
                assert self.X.isdisjoint(slow(self.I,x,self.d)[1])
        stats['witness calls']+=1
        return w

    def search(self,a,b,building):
        if self.leaf:
            return (1,self.m) if self.m in self.X else None
        U,V,c,m=self.U,self.V,self.c,self.U.m
        if a<c:
            assert not building
            if b<c:
                h,y=U.point(a)
                k,z=U.point(b)
                w=U.wit(a,b)
                if h!=k:
                    assert h==k+1 and y>=z
                    stats['wrapped arcs']+=1
                    spans=[(h,y,m),(k,c,z)]
                else:
                    spans=[(h,y,z)]
                if w:
                    return plus(w[0],self.point(w[1]))
            else:
                stats['straddled seams']+=1
                y=jump(U.I,a)
                for r in sorted(U.X):
                    if y<=r<=m:
                        return plus(1,self.point(r))
                spans=[(1,y,m)]
            for h,lo,hi in spans:
                for r in sorted(self.mark):
                    if lo<=r<=hi:
                        return plus(h,self.H[r])
            if b<c:
                return None
            a=c
        if jump(V.I,a)<=m:
            assert a<m
            if m in U.X:
                return plus(1,V.point(m))
            if m<self.d:
                if building:
                    w=V.wit(m,m)
                else:
                    w=self.H[m] if m in self.mark else None
                if w:
                    return plus(1,w)
            a=min((l for r,l in V.I.items() if r>m),default=TOP)
        return V.wit(a,b) if a<=b else None

    def segments(self,t):
        if t<=self.a:
            return
        if self.d<=t or self.leaf:
            yield self
        else:
            yield from self.U.segments(t)
            yield from self.V.segments(t)

    def target(self,x,t):
        if x>=t:
            return 0,x
        m,h=BOT,0
        for N in self.segments(t):
            d=min(N.d,t)
            assert x>=N.a
            if x<d:
                if m>max(x,jump(N.I,x)):
                    h,x=h+1,m
                if x<d:
                    if N.d>t:
                        assert N.leaf
                        p=(1,N.m) if N.m>=t else None
                    else:
                        p=N.point(x)
                    if p is None:
                        return None
                    h,x=h+p[0],p[1]
            m=max(m,N.m)
        return h,x

    def check_spans(self):
        if self.leaf:
            return
        keys=sorted({self.a,self.d-1,self.c}|set(self.I.values())|
                    {r for r in self.I if r<self.d})
        for i,a in enumerate(keys):
            assert self.point(a)==slow(self.I,a,self.d)[0]
            if self.point(a):
                for b in keys[i:]:
                    if jump(self.I,a)>=b:
                        self.wit(a,b)
        self.U.check_spans()
        self.V.check_spans()

def queries(node,full=False):
    I=node.I
    if full:
        A=[BOT]+list(I)
        B=list(I.values())+[TOP]
    else:
        A=RNG.sample([BOT]+list(I),min(5,len(I)+1))
        B=RNG.sample(list(I.values())+[TOP],min(5,len(I)+1))
    for x in A:
        ds={x:0}
        Q=deque([x]) if x in I else deque()
        while Q:
            u=Q.popleft()
            for v,l in I.items():
                if v not in ds and I[u]<=v and l<=u:
                    ds[v]=ds[u]+1
                    Q.append(v)
        for t in B:
            p=node.target(x,t)
            assert p==slow(I,x,t)[0]
            stats['target queries']+=1
            if x in I and t!=TOP and x<t:
                v=next(r for r in I if I[r]==t)
                assert (None if p is None else p[0]+1)==ds.get(v)
                stats['BFS comparisons']+=1

def timeline(intervals,events,full=False):
    # Keys supplied in advance only for constructing a stress-test tree.
    I=tokens(intervals)
    keys=[BOT]+sorted(I.values())
    frames=[(0,Node(keys,TOP,{},set()))]
    for typ,i in events:
        r=list(I)[i]
        if typ=='-':
            assert r in frames[-1][1].I
            updated=[]
            for s,old in frames:
                if r in old.I:
                    A={v:l for v,l in old.I.items() if v!=r}
                    node=Node(keys,TOP,A,old.X-{r},updated[-1][1],old,r)
                else:
                    node=old
                updated.append((s,node))
            frames=updated
            X=set()
        else:
            assert r not in frames[-1][1].I
            X={r}
        width=1
        while frames[-1][0]==width:
            X=X|frames.pop()[1].X
            width*=2
        base=frames[-1][1]
        A={**base.I,**{r:I[r] for r in X}}
        root=Node(keys,TOP,A,X,base)
        frames.append((width,root))
        queries(root,full)
        stats['online edits']+=1
        if full or RNG.randrange(10)==0:
            root.check_spans()

def static(intervals):
    I=tokens(intervals)
    keys=[BOT]+sorted(I.values())
    for bits in range(1<<len(I)):
        X={r for i,r in enumerate(I) if bits>>i&1}
        A={r:l for r,l in I.items() if r not in X}
        base=Node(keys,TOP,A,set(A))
        root=Node(keys,TOP,I,X,base)
        root.check_spans()
        queries(root,True)
        stats['static splits']+=1

def mixed(w):
    H=20*w
    for a in range(1<<w):
        for b in range(1<<w):
            I={4*(H+2*i+((a>>i)&1))+1:4*i for i in range(w)}
            I.update({4*(2*H+2*j+((b>>(j//2))&1))+1:4*(H+j)
                      for j in range(2*w)})
            I.update({4*(3*H+k)+1:4*(2*H+k) for k in range(4*w+1)})
            S=sorted((l,r) for r,l in I.items())
            assert all(l<u<=r<v for (l,r),(u,v) in zip(S,S[1:]))
            for i in range(w):
                x=4*i
                y=4*(3*H+4*i)+3
                cc=0
                for (_,r),(l,_) in zip(S,S[1:]):
                    if l>x and r<y:
                        cc+=1
                        x=r
                assert cc==2+int(not ((a|b)>>i&1))
                stats['mixed counts']+=1


def component_test(root,stride):
    def mid(x):
        return (x//stride)*stride+stride//3
    def count(N,l,r):
        if r<=l:
            return 0
        p=N.target(l,min(N.d,r))
        assert p is not None
        h,z=p
        if z<r:
            assert z>=N.d and N.m>=r
            h+=1
        return h-1
    def rec(N):
        if N.leaf:
            return [(mid(l),mid(r),0) for r,l in N.I.items()]
        A,B=rec(N.U),rec(N.V)
        if not A or not B or B[0][0]>A[-1][1]:
            return A+B
        l,m,_=A[-1]
        j=0
        while j<len(B) and B[j][0]<=m:
            j+=1
        r=max(m,B[j-1][1])
        stats['component merges']+=1
        return A[:-1]+[(l,r,count(N,l,r))]+B[j:]
    C=rec(root)
    S=[]
    for l,r in sorted((mid(l),mid(r)) for r,l in root.I.items()):
        if S and l==S[-1][0]:
            S[-1]=(l,max(r,S[-1][1]))
        elif not S or r>S[-1][1]:
            S.append((l,r))
    pts={BOT,TOP}|{x for pair in S for x in pair}
    pts.update(x+stride for x in list(pts) if x not in [BOT,TOP])
    for x in pts:
        for y in pts:
            if y<=x:
                continue
            ans=0
            for l,r,s in C:
                if x<=l and r<=y:
                    ans+=s
                elif x<r and l<y:
                    ans+=count(root,max(l,x),min(r,y))
            q=x
            direct=0
            for (_,r),(l,_) in zip(S,S[1:]):
                if q<l<=r<y:
                    q=r
                    direct+=1
            assert ans==direct,(C,S,x,y,ans,direct)
            stats['gap queries']+=1

def rebuild(B,P,keys,depth):
    # Retire one whole region, keeping H and old certificates at ancestors.
    if depth==0 or len(keys)<5:
        b=Node(keys,B.d,B.I,B.X)
        p=Node(keys,P.d,P.I,P.X,b)
        stats['regional rebuilds']+=1
        stats['changed seams']+=int(len(keys)>1 and p.c!=P.c)
        return b,p
    k=keys.index(B.c)
    if RNG.randrange(2):
        B.U,P.U=rebuild(B.U,P.U,keys[:k],depth-1)
    else:
        B.V,P.V=rebuild(B.V,P.V,keys[k:],depth-1)
    for N in (B,P):
        N.seeds.update(z for z in N.U.K if z>=N.c)
        N.K.update(N.V.K)
        for r in N.seeds:
            res=slow(N.I,r,N.d)[0]
            if res:
                N.K.add(res[1])
        ph=phi(N.D,N.H,N.K)
        assert N.phi<=ph
        N.phi=ph
        # H itself did not need any repair here.
        for x in N.D:
            assert N.H[x]==slow(N.I,x,N.d)[0]
    return B,P

def spatial_tests():
    global SHUFFLE
    SHUFFLE=True
    for _ in range(86):
        n=RNG.randrange(10,28)
        A=[(i,i+RNG.randrange(0,5)) for i in range(n)]
        A+= [tuple(sorted((RNG.randrange(n),RNG.randrange(n))))
              for _ in range(n//5)]
        RNG.shuffle(A)
        I=tokens(A)
        keys=[BOT]+sorted(I.values())
        X={r for r in I if RNG.randrange(5)==0}
        D={r:l for r,l in I.items() if r not in X}
        B=Node(keys,TOP,D,set(D))
        P=Node(keys,TOP,I,X,B)
        for j in range(7):
            B,P=rebuild(B,P,keys,RNG.randrange(1,4))
            P.check_spans()
            component_test(P,3*(len(A)+1))
            r=RNG.choice(list(P.I))
            if r in B.I:
                D={u:l for u,l in B.I.items() if u!=r}
                B=Node(keys,TOP,D,set(D),None,B,r)
            P=Node(keys,TOP,{u:l for u,l in P.I.items() if u!=r},P.X-{r},B,P,r)
    SHUFFLE=False

if __name__=='__main__':
    universe=[(l,r) for l in range(3) for r in range(l,3)]
    for n in range(1,5):
        for A in combinations_with_replacement(universe,n):
            static(A)
    for _ in range(145):
        n=RNG.randint(8,36)
        A=[(i,i+RNG.randrange(1,8)) for i in range(n)]
        if RNG.randrange(2):
            A=[tuple(sorted((RNG.randrange(n),RNG.randrange(n)))) for _ in A]
        ids=list(range(n))
        RNG.shuffle(ids)
        events=[]
        active=[]
        for i in ids:
            if active and RNG.random()<0.33:
                events.append(('-',active.pop(RNG.randrange(len(active)))))
            active.append(i)
            events.append(('+',i))
        RNG.shuffle(active)
        events+= [('-',i) for i in active]
        timeline(A,events)
    for w in (2,5,9,13):
        A=[(4*i,4*(i+w)+1) for i in range(6*w+1)]
        n=len(A)
        A+=[(0,4*(7*w+1))]*6
        timeline(A,[('+',i) for i in range(n)]+
                 [(op,i) for i in range(n,n+6) for op in '+-'])
    for w in range(1,7):
        mixed(w)
    spatial_tests()
    for k in sorted(stats):
        print(k,stats[k])
    print('PASS')
