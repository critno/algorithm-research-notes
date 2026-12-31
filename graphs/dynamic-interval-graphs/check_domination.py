#!/usr/bin/env python3
"""Array-model checks for actual two-phase fixed-fence domination.
No asymptotic speed claim: test exact tables, witness brackets, history/phi, frames and greedy optimum.
"""
from itertools import combinations_with_replacement,combinations
from collections import Counter
from random import Random
from shape_reference import Shape,build,split_leaf,balance,ST

NEG=-10**12;POS=10**12;A=0;B=1;STRIDE=1000000;SIDE=STRIDE//4

def left(l,i):return l*STRIDE+i
def right(r,i):return r*STRIDE+2*SIDE+i
def center(x):return x*STRIDE+SIDE

def h(I,x):return min((r for r,l in I.items() if l>x),default=POS)
def R(I,x):return max((r for r,l in I.items() if l<=x),default=NEG)
def f(I,x):return max(x,R(I,x))
def step(I,p,x):return h(I,x) if p==A else f(I,x)
def step2(I,p,x):return step(I,1-p,step(I,p,x))
def P(T):return -T[0],T[2]
def terminal(T):return T[1],T[2]
def add(j,T):return j+T[0],T[1],T[2]

def slow(I,p,x,d):
    if x>=d:return (0,p,x),set()
    j=0;used=set()
    while x<d:
        y=step(I,p,x)
        if (p==A and y<POS) or (p==B and y>x):used.add(y)
        x=y;p=1-p;j+=1
        assert j<=2*len(I)+4,(I,p,x,d,j)
    return (j,p,x),used

class Node:
    def __init__(self,frame,T,I,X,base,recs,deleted=None,parent=None):
        old=recs.get((frame,T.uid));self.id=(frame,T.uid);self.T=T;self.s,self.d=T.s,T.d
        self.I,self.X,self.parent=I,X,parent;self.mx=max(I,default=NEG);self.mn=min(I,default=POS)
        self.K=set() if old is None else set(old.K);self.seeds=set() if old is None else set(old.seeds)
        self.active=bool(X) or (old is not None and old.active)
        self.k=len(X) if old is None else old.k;self.q=0 if old is None else old.q+int(deleted in old.I)
        self.ch=set() if old is None else set(old.ch)
        self.H=[{},{}];self.mark=[set(),set()];self.D=[];self.seam=None;self.smark=False
        self.cut=set();self.countsplits=[0,0];self.calls=0;self.base=base
        if self.active:self.seeds.update((p,x) for p in (A,B) for x in X)
        if not T.leaf:
            self.c=T.c
            for Q,side in ((T.left,'U'),(T.right,'V')):
                J={r:l for r,l in I.items() if Q.s<=l<Q.d};Y=X & J.keys()
                C=Node(frame,Q,J,Y,getattr(base,side) if base else None,recs,deleted,self.id)
                setattr(self,side,C);self.ch.add(C.id)
            self.M,self.m=self.U.mx,self.V.mn
            self.D=sorted(r for r in self.U.I if self.c<=r<self.d)
            if self.active:self.seeds.add((B,self.m))
            self.seeds.update((p,z) for p,z in self.U.K if z>=self.c);self.K.update(self.V.K)
        else:assert len(I)<=1
        self.K.update(terminal(slow(I,p,x,self.d)[0]) for p,x in self.seeds)
        if old is not None:
            assert self.parent==old.parent and self.K>=old.K and self.s==old.s and self.d==old.d
            if not T.leaf:assert self.c==old.c
        if not T.leaf:
            self.seam=self.point(B,self.m,True);self.smark=bool(X)
            if self.smark:assert terminal(self.seam) in self.K
            for p in (A,B):
                if not self.D:continue
                if not X:
                    assert base is not None and all(x in base.H[p] for x in self.D)
                    self.H[p]={x:base.H[p][x] for x in self.D};ST['shared bridge']+=1
                elif old is None:self.fresh(p,self.D)
                elif deleted not in old.I:
                    assert self.D==old.D and self.I==old.I
                    self.H[p]=dict(old.H[p]);self.mark[p]=set(old.mark[p]);assert self.seam==old.seam
                    if old.U.T.uid!=self.U.T.uid or old.V.T.uid!=self.V.T.uid:ST['retained parent rows']+=1
                else:
                    Y={terminal(old.point(q,deleted)) for q in (A,B)}
                    j=0;runs=0
                    while j<len(self.D):
                        x=self.D[j];v=old.H[p][x]
                        if terminal(v) not in Y:
                            self.H[p][x]=v
                            if x in old.mark[p]:self.mark[p].add(x)
                            j+=1
                        else:
                            k=j+1
                            while k<len(self.D) and old.H[p][self.D[k]]==v:k+=1
                            self.fresh(p,self.D[j:k]);j=k;runs+=1
                    assert runs<=6;ST['dirty runs']+=runs
        self.Phi={(p,a,b) for p in (A,B) for a,b in zip(self.D,self.D[1:]) if self.H[p][a][0]==self.H[p][b][0] and self.H[p][a][2]<self.H[p][b][2] and any(q==self.H[p][a][1] and self.H[p][a][2]<=z<=self.H[p][b][2] for q,z in self.K)}
        assert len(self.Phi)<=12*len(self.K)
        hist=sum(len(recs[c].K) for c in self.ch)
        assert len(self.K)<=2*self.k+3*self.q+int(self.active)+hist,(self.id,self.k,self.q,len(self.K),hist)
        if old is not None:
            assert len(old.Phi-self.Phi)<=28 and self.cut<=self.Phi-old.Phi
            if deleted not in old.I:assert old.Phi<=self.Phi
        else:assert self.cut<=self.Phi
        assert all(t<=2 for t in self.countsplits)
        for p in (A,B):
            for x in self.D:
                z,used=slow(self.I,p,x,self.d)
                assert z==self.H[p][x]==self.point(p,x)==self.point(p,x,True),(self.I,p,x,z,self.H[p][x])
                if x in self.mark[p]:assert terminal(z) in self.K
                else:assert x not in X and self.X.isdisjoint(used) and base is not None and base.H[p][x]==z
                ST['bridge rows']+=1
        if not T.leaf:
            v,used=slow(I,B,self.m,self.d)
            assert v==self.seam and (self.smark or X.isdisjoint(used))
            ST['seam rows']+=1
        assert self.calls<=30+2*len(self.cut)
        ST['fresh calls']+=self.calls;ST['record checks']+=1
        recs[self.id]=self

    def b0(self):return min(self.M,min((l for r,l in self.V.I.items() if r>self.M),default=POS))
    def point(self,p,x,build=False):
        if x>=self.d:return (0,p,x)
        assert x>=self.s
        if self.T.leaf:return slow(self.I,p,x,self.d)[0]
        if x<self.c:
            assert not build
            j,q,y=self.U.point(p,x);z=min(y,self.m) if q==B else y
            if z>=self.d:return (j,q,z)
            if q==B and y>self.m:return add(j,self.seam)
            return add(j,self.H[q][z])
        if p==B:
            if x>=self.b0():return self.V.point(B,x)
            j=1
        else:
            y=h(self.V.I,x)
            if y>=self.d:return (1,B,y)
            if y>=self.b0():return self.V.point(A,x)
            j=2
        if self.M>=self.d:return (j,A,self.M)
        return add(j,self.V.point(A,self.M) if build else self.H[A][self.M])

    def fresh(self,p,D):
        self.calls+=1;a,b=D[0],D[-1];s,t=self.point(p,a,True),self.point(p,b,True)
        if s[0]!=t[0]:
            i=next(i for i,x in enumerate(D) if self.point(p,x,True)[0]<s[0]);self.countsplits[p]+=1
        else:
            w=next((x for x in D if x in self.X),None)
            z=self.point(p,w,True) if w is not None else self.wit(p,a,b,True)
            if z is None:
                for x in D:self.H[p][x]=self.base.H[p][x]
                ST['clear']+=1;return
            assert terminal(z) in self.K and P(s)<=P(z)<=P(t)
            if s==t:
                for x in D:self.H[p][x]=s;self.mark[p].add(x)
                ST['paint']+=1;return
            i=next(i for i,x in enumerate(D) if self.point(p,x,True)[2]>(z[2]-1 if s[2]<z[2] else z[2]));self.cut.add((p,D[i-1],D[i]))
        assert 0<i<len(D);self.fresh(p,D[:i]);self.fresh(p,D[i:])

    def lift(self,j,p,y):
        x=min(y,self.m) if p==B else y
        return add(j,self.point(p,x))

    def suffix(self,j,p,lo,hi):
        if p==B:
            w=next((w for w in self.D if lo<=w<=min(hi,self.m) and w in self.mark[B]),None)
            if w is not None:return add(j,self.H[B][w])
            if hi>=self.m and self.smark:return add(j,self.seam)
        else:
            w=next((w for w in self.D if lo<=w<=hi and w in self.mark[A]),None)
            if w is not None:return add(j,self.H[A][w])
        return None

    def wit(self,p,a,b,build=False):
        assert self.s<=a<=b<self.d and step2(self.I,p,a)>=b,(self.id,p,a,b,step2(self.I,p,a))
        s,t=self.point(p,a,build),self.point(p,b,build);z=self.search(p,a,b,build)
        if z is not None:
            assert z[1]==(p+z[0])%2 and z[2]>=self.d and (z[2] in self.I or (z[1]==B and z[2]==POS)) and terminal(z) in self.K and P(s)<=P(z)<=P(t),(self.id,p,a,b,s,t,z,self.I)
        else:
            pts={a,b}|{x for l in self.I.values() for x in (l,l-.5) if a<=x<=b}
            for x in pts:assert self.X.isdisjoint(slow(self.I,p,x,self.d)[1]),(self.id,p,a,b,x,self.X,self.I)
        ST['witness checks']+=1
        return z

    def search(self,p,a,b,build=False):
        if not self.X:return None
        if self.T.leaf:
            if p==B and self.mx>a and self.mx in self.X:return self.point(p,a)
            return None
        U,V,c,M,m=self.U,self.V,self.c,self.M,self.m
        if a<c:
            assert not build
            if b<c:
                q=U.wit(p,a,b)
                if q is not None:return self.lift(*q)
                s,t=U.point(p,a),U.point(p,b)
                for j in range(t[0],s[0]+1):
                    mode=(p+j)%2;lo=s[2] if j==s[0] else c;hi=t[2] if j==t[0] else POS
                    q=self.suffix(j,mode,lo,hi)
                    if q is not None:return q
                if s[0]>t[0]:ST['left wrap']+=1
                return None
            # Cross seam: real left subspan cut just below c, possibly split by first-hop fence.
            th=max((l for r,l in U.I.items() if r<c),default=NEG) if p==A else min((l for r,l in U.I.items() if r>=c),default=POS)
            # Symbolic predecessor cuts are represented by .5 because literal event keys are integers.
            for lo,hi,j in ((a,min(c-.5,th-.5),2),(max(a,th),c-.5,1)):
                if lo>hi:continue
                w1,w2=step(U.I,p,lo),step(U.I,p,hi)
                if j==1:
                    assert w1>=c;z1,z2=w1,w2
                else:
                    assert w2<c;z1,z2=step(U.I,1-p,w1),step(U.I,1-p,w2);assert z1>=c
                x=next((w for w in U.X if w1<=w<=w2),None)
                if x is not None:
                    if j==1:return self.lift(1,1-p,x)
                    q=U.point(1-p,x);assert q[0]==1
                    return self.lift(2,q[1],q[2])
                if j==2:
                    x=next((w for w in U.X if z1<=w<=z2),None)
                    if x is not None:return self.lift(2,p,x)
                q=self.suffix(j,(p+j)%2,z1,z2)
                if q is not None:return q
                ST['cross seam subspan']+=1
            a=c
        # phase-specific V-only switch
        b0=self.b0();th=b0 if p==B else max((l for r,l in V.I.items() if r<min(self.d,b0)),default=NEG)
        if a<th:
            j0=1 if p==B else 2
            if p==A:
                y1,y2=h(V.I,a),h(V.I,min(b,th-.5))
                w=next((w for w in V.X if y1<=w<=y2),None)
                if w is not None:return add(1,self.point(B,w,build))
            if M in U.X:return add(j0,V.point(A,M))
            if M<self.d:
                if build:
                    w=V.wit(A,M,M)
                    if w is not None:return add(j0,w)
                elif M in self.mark[A]:return add(j0,self.H[A][M])
        if b>=th:return V.wit(p,max(a,th),b)
        return None

class Frame:
    counter=0
    def __init__(self,width,X):
        Frame.counter+=1;self.uid=Frame.counter;self.width=width;self.X=dict(X)

def refresh(T,frames,recs,deleted=None):
    I={};base=None
    for F in frames:
        I.update(F.X)
        base=Node(F.uid,T,dict(I),set(F.X),base,recs,deleted)
    return base

def dom_brute(I):
    E=[(l//STRIDE,r//STRIDE) for r,l in I.items()];n=len(E)
    masks=[sum(1<<j for j,(a,b) in enumerate(E) if a<=r and l<=b) for l,r in E]
    # brute subset sizes, independent of greedy.
    full=(1<<n)-1
    for k in range(n+1):
        for S in combinations(range(n),k):
            m=0
            for i in S:m|=masks[i]
            if m==full:return k
    raise AssertionError

def check_root(root,rng,brute=True):
    z=root.point(A,NEG);assert z==slow(root.I,A,NEG,POS)[0] and z[1:]==(B,POS) and z[0]%2==1
    if brute and len(root.I)<=14:assert (z[0]-1)//2==dom_brute(root.I),(root.I,z,dom_brute(root.I));ST['brute domination']+=1
    ST['root values']+=1
    for _ in range(4):
        p=rng.randrange(2);x=center(rng.randint(-2,35));assert root.point(p,x)==slow(root.I,p,x,POS)[0]
        ST['root noninitial states']+=1

def stress(root,rng):
    stack=[root]
    while stack:
        N=stack.pop()
        if not N.T.leaf:stack.extend((N.U,N.V))
        pts=sorted(({N.s}|set(N.I)|set(N.I.values())|({N.c,N.c-.5} if not N.T.leaf else set()))-{NEG,POS})
        pts=[x for x in pts if N.s<=x<N.d]
        for p in (A,B):
            for _ in range(min(7,len(pts))):
                a=rng.choice(pts);up=step2(N.I,p,a);bs=[b for b in pts if a<=b<=up]
                if bs:
                    N.wit(p,a,rng.choice(bs));ST['explicit interval witnesses']+=1

def exact_history(recs):
    m=max(1,max((len(x.T.boundaries()) for x in recs.values()),default=1));maxh=0
    for rid,node in recs.items():
        u=node;z=1;seen={rid}
        while u.parent is not None:
            assert u.parent in recs and u.parent not in seen
            seen.add(u.parent);u=recs[u.parent];z+=1
        maxh=max(maxh,z)
        for c in node.ch:assert recs[c].parent==rid
        assert len(node.K)<=2*node.k+3*node.q+int(node.active)+sum(len(recs[c].K) for c in node.ch)
    assert sum(len(x.K) for x in recs.values())<=maxh*sum(2*x.k+3*x.q+int(x.active) for x in recs.values())
    ST['history epochs']+=1;ST['lifetime records']+=len(recs)

def run_online(seed):
    rng=Random(seed);T=build([NEG],POS);frames=[Frame(10**9,{})];recs={};live={};stamp=0;longkey=None
    refresh(T,frames,recs)
    for st in range(55):
        if st%10==8:insert=True;l,r=-2,40;long=True
        elif st%10==9 and longkey in live:insert=False;dead=longkey
        elif len(live)<2 or (len(live)<12 and rng.random()<.62):
            insert=True;l=rng.randrange(22);r=l+rng.randrange(9);long=False
        else:insert=False;dead=rng.choice(list(live))
        if insert:
            stamp+=1;l,r=left(l,stamp),right(r,stamp);T=split_leaf(T,l);T,_=balance(T)
            refresh(T,frames,recs);live[r]=l;X={r:l}
            if long:longkey=r
        else:
            live.pop(dead)
            for F in frames:F.X.pop(dead,None)
            refresh(T,frames,recs,dead);X={}
        width=1
        while len(frames)>1 and frames[-1].width==width:
            old=frames.pop();X={**old.X,**X};width*=2;ST['binary carry']+=1
        frames.append(Frame(width,X));root=refresh(T,frames,recs);assert root.I==live;check_root(root,rng)
        if st%5==0:stress(root,rng)
        ST['online edit']+=1
    exact_history(recs)

def small():
    rng=Random(42)
    for n in range(5):
        for arr in combinations_with_replacement([(a,b) for a in range(3) for b in range(a,3)],n):
            I={right(b,i+1):left(a,i+1) for i,(a,b) in enumerate(arr)};T=build([NEG]+sorted(I.values()),POS)
            ks=list(I)
            for bits in range(1<<n):
                base={r:I[r] for i,r in enumerate(ks) if bits>>i&1};X={r:l for r,l in I.items() if r not in base};recs={};frames=[Frame(10**9,base),Frame(1,X)]
                root=refresh(T,frames,recs);check_root(root,rng)
                if bits%3==0:stress(root,rng)
                if ks and bits%2==0:
                    dead=ks[bits%len(ks)];
                    for F in frames:F.X.pop(dead,None)
                    root=refresh(T,frames,recs,dead);check_root(root,rng)
                exact_history(recs);ST['small partition']+=1

def long_cover(n):
    rng=Random(n);I={right(i+1,i+1):left(i,i+1) for i in range(n)};T=build([NEG]+sorted(I.values()),POS);frames=[Frame(10**9,I)];recs={};stamp=n
    root=refresh(T,frames,recs);assert (root.point(A,NEG)[0]-1)//2==(n+2)//3
    for _ in range(3):
        stamp+=1;r=right(n,stamp);l=left(0,stamp);T=split_leaf(T,l);T,_=balance(T);refresh(T,frames,recs)
        for ins in (True,False):
            if ins:X={r:l}
            else:
                for F in frames:F.X.pop(r,None)
                refresh(T,frames,recs,r);X={}
            width=1
            while len(frames)>1 and frames[-1].width==width:
                G=frames.pop();X={**G.X,**X};width*=2
            frames.append(Frame(width,X));root=refresh(T,frames,recs)
            assert (root.point(A,NEG)[0]-1)//2==(1 if ins else (n+2)//3)
            stress(root,rng);ST['large cover edits']+=1;ST['latent intervals']+=n
    exact_history(recs)

if __name__=='__main__':
    small()
    for seed in range(8):run_online(123783+seed)
    long_cover(90)
    for key,val in sorted(ST.items()):print(key,val)
    print('PASS')
