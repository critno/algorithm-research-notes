#!/usr/bin/env python3
"""Independent fixed-fence validation: real online boundary insertion, weight-rebuild,
actual binary-counter prefix frames, historical certificates and sparse repair.
Array implementation is correctness/accounting evidence, not a fast tree implementation.
"""
from dataclasses import dataclass
from collections import Counter,deque
from random import Random

NEG=-10**12;POS=10**12; ST=Counter(); serial=0; fserial=0

def key_new():
    global serial
    serial+=1;return serial

def pair(p):return -p[0],p[1]
def add(h,p):return None if p is None else (h+p[0],p[1])
def direct(I,x,t):
    used=[]
    while x<t:
        r=max((r for r,l in I.items() if l<=x),default=NEG)
        if r<=x:return None,used
        x=r;used.append(r)
    return (len(used),x),used

def getmax(I,x):return max((r for r,l in I.items() if l<=x),default=NEG)

@dataclass(frozen=True)
class Shape:
    uid:int; s:int; d:int; left:object=None; right:object=None
    @property
    def leaf(self):return self.left is None
    @property
    def c(self):return self.right.s
    @property
    def size(self):return 1 if self.leaf else self.left.size+self.right.size
    @property
    def height(self):return 1 if self.leaf else 1+max(self.left.height,self.right.height)
    def boundaries(self):return [self.s] if self.leaf else self.left.boundaries()+self.right.boundaries()

def build(bounds,d):
    if len(bounds)==1:return Shape(key_new(),bounds[0],d)
    k=len(bounds)//2;c=bounds[k]
    return Shape(key_new(),bounds[0],d,build(bounds[:k],c),build(bounds[k:],d))

def split_leaf(T,x):
    assert T.s<x<T.d or (not T.leaf and T.s<=x<T.d)
    if T.leaf:
        assert T.s<x<T.d
        ST['real inserted leaf boundaries']+=1
        return build([T.s,x],T.d)
    if x<T.c:return Shape(T.uid,T.s,T.d,split_leaf(T.left,x),T.right)
    return Shape(T.uid,T.s,T.d,T.left,split_leaf(T.right,x))

def balance(T):
    if T.leaf:return T,False
    if 4*max(T.left.size,T.right.size)>3*T.size:
        ST['real regional rebuilds']+=1;ST['rebuilt leaf volume']+=T.size
        return build(T.boundaries(),T.d),True
    U,done=balance(T.left)
    if done:return Shape(T.uid,T.s,T.d,U,T.right),True
    V,done=balance(T.right)
    return Shape(T.uid,T.s,T.d,T.left,V),done

class Rec:
    def __init__(self,F,T,I,X,base,old,allrecords,deleted=None,parent=None):
        self.F,self.T,self.I,self.X,self.base=F,T,I,X,base
        self.s,self.d=T.s,T.d;self.M=max(I,default=NEG)
        self.parent=parent
        self.id=(F,T.uid)
        self.A=set() if old is None else set(old.A)
        self.K=set() if old is None else set(old.K)
        self.history_children=set() if old is None else set(old.history_children)
        self.k=len(X) if old is None else old.k
        self.q=0 if old is None else old.q+int(deleted in old.I)
        self.A.update(X)
        self.H={};self.color=set();self.D=[];self.splits=set();self.countsplits=0;self.calls=0
        if not T.leaf:
            self.c=T.c
            for Q,side in ((T.left,'U'),(T.right,'V')):
                J={r:l for r,l in I.items() if Q.s<=l<Q.d};Y=X & J.keys()
                basenode=getattr(base,side) if base is not None else None
                # Parent old child may have been replaced: find by exact uid, never shape position alone.
                last=allrecords.get((F,Q.uid))
                R=Rec(F,Q,J,Y,basenode,last,allrecords,deleted,self.id)
                setattr(self,side,R);self.history_children.add(R.id)
            self.A.update(z for z in self.U.K if z>=self.c)
            self.K.update(self.V.K)
            self.D=sorted(r for r in self.U.I if self.c<=r<self.d)
        else:assert len(I)<=1
        self.K.update(p[1] for x in self.A for p,_ in [direct(I,x,self.d)] if p is not None)
        if old is not None:
            assert old.parent==self.parent and old.s==self.s and old.d==self.d and (T.leaf or old.c==self.c)
            assert old.K<=self.K
        if self.D:
            p=self.point(self.D[0],True)
            if p is None:self.H={x:None for x in self.D}
            elif not X:
                assert base is not None and all(x in base.H for x in self.D)
                self.H={x:base.H[x] for x in self.D}
                ST['shared base records']+=1
            elif old is None:self.fresh(self.D)
            elif deleted not in old.I:
                assert self.D==old.D and self.I==old.I
                self.H=dict(old.H);self.color=set(old.color)
                if not T.leaf and (old.U.T.uid!=self.U.T.uid or old.V.T.uid!=self.V.T.uid):
                    ST['retained ancestor over replacement']+=1
            else:
                dirty=old.point(deleted);y=dirty[1] if dirty is not None else None
                dirtyblocks=[];keep=[]
                i=0
                while i<len(self.D):
                    x=self.D[i];pold=old.H[x]
                    assert pold is not None
                    if pold[1]!=y:
                        self.H[x]=pold
                        if x in old.color:self.color.add(x)
                        i+=1
                    else:
                        j=i+1
                        while j<len(self.D) and old.H[self.D[j]]==pold:j+=1
                        self.fresh(self.D[i:j]);dirtyblocks.append((i,j));i=j
                assert len(dirtyblocks)<=2
                ST['dirty runs']+=len(dirtyblocks)
        self.Phi={(a,b) for a,b in zip(self.D,self.D[1:]) if self.H[a] is not None and self.H[b] is not None and self.H[a][0]==self.H[b][0] and self.H[a][1]<self.H[b][1] and any(self.H[a][1]<=z<=self.H[b][1] for z in self.K)}
        assert len(self.Phi)<=4*len(self.K)
        hist=sum(len(allrecords[c].K) for c in self.history_children)
        assert len(self.K)<=self.k+self.q+hist,(self.id,self.k,self.q,len(self.K),hist)
        if old is not None:
            assert len(old.Phi-self.Phi)<=6
            assert self.splits<=self.Phi-old.Phi
            if deleted not in old.I:assert old.Phi<=self.Phi
        else:assert self.splits<=self.Phi
        assert self.countsplits<=1
        assert self.calls<=6+2*len(self.splits)
        ST['fresh calls']+=self.calls;ST['history certificate records']+=1
        for x in self.D:
            val,path=direct(self.I,x,self.d)
            assert val==self.H[x]==self.point(x)==self.point(x,True)
            if val is not None:
                if x in self.color:assert val[1] in self.K
                else:assert x not in self.X and self.X.isdisjoint(path) and self.base is not None and self.base.H[x]==val
            ST['row checks']+=1
        # A component oracle in this model can be recomputed from two child lists.
        self.comp=self.components()
        self.check_components()
        allrecords[self.id]=self

    def point(self,x,build=False):
        if x>=self.d:return (0,x)
        assert x>=self.s
        if self.T.leaf:return (1,self.M) if self.M>=self.d else None
        if x<self.c:
            assert not build
            p=self.U.point(x)
            return p if p is None or p[1]>=self.d else add(p[0],self.H[p[1]])
        M=self.U.M
        if getmax(self.V.I,x)>M:return self.V.point(x)
        if M<=x:return None
        if M>=self.d:return (1,M)
        return add(1,self.V.point(M) if build else self.H[M])

    def colored(self,a,b):return next((x for x in self.D if a<=x<=b and x in self.color),None)

    def fresh(self,D):
        self.calls+=1;a,b=D[0],D[-1]
        A,B=self.point(a,True),self.point(b,True)
        assert A is not None and B is not None
        if A[0]!=B[0]:
            assert A[0]==B[0]+1
            idx=next(i for i,x in enumerate(D) if self.point(x,True)[0]==B[0]);self.countsplits+=1
        else:
            x=next((x for x in D if x in self.X),None)
            w=self.point(x,True) if x is not None else self.witness(a,b,True)
            if w is None:
                for x in D:self.H[x]=self.base.H[x]
                return
            assert w[1] in self.K and pair(A)<=pair(w)<=pair(B)
            if A==B:
                for x in D:self.H[x]=A;self.color.add(x)
                return
            z=w[1]
            idx=next(i for i,x in enumerate(D) if self.point(x,True)[1]>(z-1 if A[1]<z else z))
            self.splits.add((D[idx-1],D[idx]))
        assert 0<idx<len(D)
        self.fresh(D[:idx]);self.fresh(D[idx:])

    def witness(self,a,b,build=False):
        A,B=self.point(a,build),self.point(b,build)
        assert self.s<=a<=b<self.d and getmax(self.I,a)>=b and A is not None and B is not None
        ans=self.search(a,b,build)
        if ans is not None:
            assert ans[1]>=self.d and ans[1] in self.K and ans[1] in self.I and pair(A)<=pair(ans)<=pair(B),(self.id,a,b,A,B,ans)
        else:
            for x in {a,b}|{l for l in self.I.values() if a<=l<=b}:
                assert self.X.isdisjoint(direct(self.I,x,self.d)[1])
        ST['independent witnesses']+=1
        return ans

    def search(self,a,b,build=False):
        if self.T.leaf:return (1,self.M) if self.M in self.X else None
        U,V,c,M=self.U,self.V,self.c,self.U.M
        if a<c:
            assert not build
            if b<c:
                A,B=U.point(a),U.point(b);h,y=A;k,z=B;r=U.witness(a,b)
                if r is not None:return add(r[0],self.point(r[1]))
                if h==k:checks=[(h,y,z)]
                else:
                    assert h==k+1 and y>=z
                    checks=[(h,y,M),(k,c,z)];ST['wrapped witnesses']+=1
                for w,lo,hi in checks:
                    x=self.colored(lo,hi)
                    if x is not None:return add(w,self.H[x])
                return None
            lo=getmax(U.I,a)
            x=next((x for x in U.X if lo<=x<=M),None)
            if x is not None:return add(1,self.point(x))
            x=self.colored(lo,M)
            if x is not None:return add(1,self.H[x])
            a=c;ST['crossed witness seam']+=1
        threshold=min((l for r,l in V.I.items() if r>M),default=POS)
        if a<threshold:
            assert M>a
            if M in self.X:return add(1,V.point(M))
            if M<self.d:
                if build:
                    w=V.witness(M,M)
                    if w is not None:return add(1,w)
                elif M in self.color:return add(1,self.H[M])
        if b>=threshold:return V.witness(max(a,threshold),b)
        return None

    def canonical_prefix(self,t):
        if self.s>=t:return []
        if self.d<=t or self.T.leaf:return [self]
        return self.U.canonical_prefix(t)+self.V.canonical_prefix(t)

    def target(self,x,t):
        assert x>=self.s
        if x>=t:return (0,x)
        # Direct actual prefix scan, prefix maximum only of prior complete blocks.
        ans=0;B=NEG;limit=min(t,self.d)
        for N in self.canonical_prefix(limit):
            stop=min(N.d,limit)
            if x>=stop:
                B=max(B,N.M);continue
            assert x>=N.s
            if B>max(x,getmax(N.I,x)):
                x=B;ans+=1
            if x<stop:
                if stop<N.d:
                    assert N.T.leaf
                    if N.M<stop:return None
                    ans+=1;x=N.M
                else:
                    p=N.point(x)
                    if p is None:return None
                    ans+=p[0];x=p[1]
            B=max(B,N.M)
        assert x>=limit
        if x<t:
            if self.M<t:return None
            x=self.M;ans+=1
        return (ans,x)

    def components(self):
        # Real intervals represented by integer normalized coordinates.
        # Components are tested using original real endpoints below.
        if self.T.leaf:
            return [] if not self.I else [(min(self.I.values())//STRIDE,self.M//STRIDE)]
        U,V=list(self.U.comp),list(self.V.comp)
        if not U:return V
        l,r=U[-1];j=0
        while j<len(V) and V[j][0]<=r:j+=1
        if not j:return U+V
        rr=max(r,V[j-1][1]);ST['merged components']+=1
        val=self.target(center(l),center(rr));assert val is not None
        assert val==direct(self.I,center(l),center(rr))[0]
        return U[:-1]+[(l,rr)]+V[j:]

    def check_components(self):
        ans=[]
        for l,r in sorted((l//STRIDE,r//STRIDE) for r,l in self.I.items()):
            if ans and l<=ans[-1][1]:ans[-1]=(ans[-1][0],max(ans[-1][1],r))
            else:ans.append((l,r))
        assert ans==self.comp
        for l,r in ans:
            val=self.target(center(l),center(r));assert val==direct(self.I,center(l),center(r))[0]
        ST['component checks']+=1

STRIDE=1000000
SIDE=STRIDE//4

def left(l,i):return l*STRIDE+i
def right(r,i):return r*STRIDE+2*SIDE+i
def center(x):return x*STRIDE+SIDE

class Frame:
    def __init__(self,width,X):
        global fserial
        fserial+=1;self.id=fserial;self.width=width;self.X=dict(X);self.root=None

def refresh(T,frames,records,deleted=None):
    I={};base=None
    for fr in frames:
        I.update(fr.X)
        fr.root=Rec(fr.id,T,dict(I),set(fr.X),base,records.get((fr.id,T.uid)),records,deleted)
        base=fr.root
    return base

def check_graph(root,rng):
    keys=list(root.I)
    if not keys:return
    for _ in range(12):
        u,v=rng.choice(keys),rng.choice(keys);A=(root.I[u]//STRIDE,u//STRIDE);B=(root.I[v]//STRIDE,v//STRIDE)
        query=None
        if u==v:query=0
        elif max(A[0],B[0])<=min(A[1],B[1]):query=1
        else:
            if A[1]>B[0]:u,v=v,u;A,B=B,A
            p=root.target(u,root.I[v]);query=None if p is None else p[0]+1
        q=deque([u]);dist={u:0}
        while q:
            a=q.popleft();al,ar=root.I[a]//STRIDE,a//STRIDE
            for b,bl in root.I.items():
                if b not in dist and al<=b//STRIDE and bl//STRIDE<=ar:dist[b]=dist[a]+1;q.append(b)
        assert query==dist.get(v),(A,B,query,dist.get(v),root.I)
        ST['online BFS']+=1
    for _ in range(12):
        x,t=sorted((center(rng.randint(-3,30)),center(rng.randint(-3,30))))
        assert root.target(x,t)==direct(root.I,x,t)[0]
        ST['arbitrary target checks']+=1

def stress_witnesses(root,rng):
    stack=[root]
    while stack:
        N=stack.pop()
        if not N.T.leaf:stack.extend((N.U,N.V))
        points=sorted(({N.s} | set(N.I) | set(N.I.values()) | ({N.c} if not N.T.leaf else set()))-{NEG,POS})
        points=[a for a in points if N.s<=a<N.d]
        if not points:continue
        for _ in range(12):
            a=rng.choice(points);F=getmax(N.I,a)
            if F<a or N.point(a) is None:continue
            choices=[b for b in points if a<=b<=F]
            if choices:
                N.witness(a,rng.choice(choices));ST['stress witness queries']+=1

def long_restore(n):
    rng=Random(701+n)
    I={right(i+1,i+1):left(i,i+1) for i in range(n)}
    T=build([NEG]+sorted(I.values()),POS);base=Frame(1000000,I);frames=[base];records={};stamp=n
    root=refresh(T,frames,records)
    u=right(1,1);v=right(n,n)
    assert root.target(u,root.I[v])[0]+1==n-1
    assert root.target(center(0),center(n))[0]-1==n-1
    stress_witnesses(root,rng)
    for rep in range(5):
        stamp+=1; l,r=left(0,stamp),right(n,stamp)
        T=split_leaf(T,l);T,_=balance(T);refresh(T,frames,records)
        # Each add/remove simulates normal binary-counter frame carry.
        for insert in (True,False):
            if not insert:
                for fr in frames:fr.X.pop(r,None)
                refresh(T,frames,records,r)
            new=Frame(1,{r:l} if insert else {});width=1;X=dict(new.X)
            while len(frames)>1 and frames[-1].width==width:
                fr=frames.pop();X={**fr.X,**X};width*=2
                ST['binary frame carries']+=1
            frames.append(new if width==1 else Frame(width,X));root=refresh(T,frames,records)
            assert root.target(u,root.I[v])[0]+1==(2 if insert else n-1)
            assert root.target(center(0),center(n))[0]-1==(0 if insert else n-1)
            stress_witnesses(root,rng)
            ST['long rollback edits']+=1;ST['bulk latent skyline items']+=n
    # Validate final exact history tree accounting for large retained baseline.
    maxh=0
    for rid,rec in records.items():
        u0=rec;h=1;seen={rid}
        while u0.parent is not None:
            assert u0.parent not in seen and u0.parent in records
            seen.add(u0.parent);u0=records[u0.parent];h+=1
        maxh=max(maxh,h)
        for child in rec.history_children:assert records[child].parent==rid
        assert len(rec.K)<=rec.k+rec.q+sum(len(records[c].K) for c in rec.history_children)
    assert sum(len(rec.K) for rec in records.values())<=maxh*sum(rec.k+rec.q for rec in records.values())
    ST['lifetime accounting epochs']+=1;ST['unique lifetime records']+=len(records)

def run(seed):
    rng=Random(seed);T=build([NEG],POS);records={};frames=[Frame(1000000,{})];live={};stamp=0
    root=refresh(T,frames,records)
    longkey=None
    for step in range(55):
        if step%10==8:
            do_insert=True; l,r=-2,32;long=True
        elif step%10==9 and longkey in live:
            do_insert=False;dead=longkey;long=False
        elif not live or rng.random()<.65:
            do_insert=True;l=rng.randint(0,20);r=l+rng.randint(0,8);long=False
            # monotonically ordered inserts early force genuine rebalancing.
            if step<7:l=step;r=step+2
        else:
            do_insert=False;dead=rng.choice(list(live));long=False
        if do_insert:
            stamp+=1;l,r=left(l,stamp),right(r,stamp)
            T=split_leaf(T,l);T,_=balance(T)
            assert T.height<=20
            # Real insertion separator creation happens before current frame new member.
            refresh(T,frames,records)
            live[r]=l;new=Frame(1,{r:l})
            if long:longkey=r
        else:
            assert dead in live;del live[dead]
            for fr in frames:fr.X.pop(dead,None)
            refresh(T,frames,records,dead);new=Frame(1,{})
        frames.append(new)
        # merge binary widths, create only final merged frame; preceding prefix stays.
        width=1;X=dict(new.X)
        frames.pop()
        while len(frames)>1 and frames[-1].width==width:
            tail=frames.pop();X={**tail.X,**X};width*=2
            ST['binary frame carries']+=1
        frames.append(new if width==1 else Frame(width,X))
        root=refresh(T,frames,records)
        assert root.I==live
        check_graph(root,rng)
        if step%4==0:stress_witnesses(root,rng)
        ST['actual online edits']+=1
    # Every record has a unique containing parent lifetime; sum history sizes using
    # recorded child identities and never charge a retired child twice to same parent.
    maxh=0
    for rid,rec in records.items():
        u=rec;h=1;seen={rid}
        while u.parent is not None:
            assert u.parent not in seen and u.parent in records
            seen.add(u.parent);u=records[u.parent];h+=1
        maxh=max(maxh,h)
        for child in rec.history_children:assert records[child].parent==rid
        assert len(rec.K)<=rec.k+rec.q+sum(len(records[c].K) for c in rec.history_children)
    assert sum(len(rec.K) for rec in records.values())<=maxh*sum(rec.k+rec.q for rec in records.values())
    ST['unique lifetime records']+=len(records);ST['lifetime accounting epochs']+=1

if __name__=='__main__':
    for s in range(14):run(900713+s)
    long_restore(80)
    long_restore(160)
    for k,v in sorted(ST.items()):print(k,v)
    print('PASS')
