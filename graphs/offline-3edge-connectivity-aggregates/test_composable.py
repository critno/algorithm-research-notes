"""Exact small tests of annotated cactus compression and full offline recursion.
Brute enumeration computes the static 3ECC partition; this is not a fast implementation.
"""
from itertools import combinations
from collections import defaultdict,deque
from random import Random

Z=(0,0,0)
EMPTY={i:(0,0,Z) for i in (1,2,3)}
def plus(x,y):return (x[0]+y[0],max(x[1],y[1]),x[2]+y[2])
def one(w):return (1,w,w*w)
def e(u,v,table=EMPTY):return (u,v,table)

def lambdas(V,E):
    L={(u,v):3 for u in V for v in V}
    V=list(V);n=len(V)
    # all cuts with first side containing first vertex
    for mask in range(1<<(max(0,n-1))):
        A={V[i] for i in range(1,n) if mask>>(i-1)&1}
        if not A:continue
        k=min(3,sum((u in A)!=(v in A) for u,v,_ in E))
        for u in A:
            for v in V:
                if v not in A:L[u,v]=L[v,u]=min(L[u,v],k)
    return L

def materialize(Eedge,l,w,B):
    u,v,tab=Eedge;a,b,z=tab[l]
    w[u]+=a;w[v]+=b
    return plus(B,z)

def evaluate(w,E,B):
    w=w.copy()
    L=lambdas(w,E)
    for ed in E:
        u,v,_=ed;B=materialize(ed,L[u,v],w,B)
    S=defaultdict(int)
    for u in w:
        rep=min(v for v in w if L[u,v]==3)
        S[rep]+=w[u]
    for x in S.values():B=plus(B,one(x))
    return B

def find_blocks(w,E):
    # For each unclassified physical edge, find a path avoiding it.
    # In a cactus it is uniquely the rest of that cycle, or not present.
    adj=defaultdict(list)
    for i,(u,v,_) in enumerate(E):
        assert u!=v
        adj[u].append((v,i));adj[v].append((u,i))
    seen=set();blocks=[]
    for i,(u,v,_) in enumerate(E):
        if i in seen:continue
        Q=[v];p={v:(None,None)}
        for x in Q:
            for y,j in adj[x]:
                if i!=j and y not in p:p[y]=(x,j);Q.append(y)
        if u not in p:
            blocks.append(([u,v],[i],False));seen.add(i);continue
        # cyclic walk u --(i)--> v --path--> u
        vs=[u];ids=[i];at=u;back=[]
        while at!=v:
            nxt,j=p[at];back.append((at,j));at=nxt
        for at,j in reversed(back):
            vs.append(p[at][0]);ids.append(j)
        assert len(vs)==len(ids) and len(set(vs))==len(vs)
        for k,j in enumerate(ids):
            assert set(E[j][:2])=={vs[k],vs[(k+1)%len(vs)]},(vs,ids,k,E)
        assert not seen.intersection(ids)
        seen.update(ids);blocks.append((vs,ids,True))
    return blocks

def reduce(w,E,T,B):
    # Contract true current static 3ECCs; parent annotations are evaluated at 3
    L=lambdas(w,E);rep={u:min(v for v in w if L[u,v]==3) for u in w}
    nw=defaultdict(int)
    for u,x in w.items():nw[rep[u]]+=x
    ee=[]
    for u,v,tab in E:
        u,v=rep[u],rep[v];ed=(u,v,tab)
        if u==v:B=materialize(ed,3,nw,B)
        else:ee.append(ed)
    w=dict(nw);E=ee;T={rep[u] for u in T}
    blocks=find_blocks(w,E)
    # Terminal-Steiner subtree of block-incidence forest.
    A=defaultdict(set)
    for u in w:A[('v',u)]
    for i,(vs,ids,cyc) in enumerate(blocks):
        b=('b',i)
        for u in vs:A[b].add(('v',u));A[('v',u)].add(b)
    alive=set(A);Q=deque(x for x in alive if len(A[x])<=1 and not(x[0]=='v' and x[1] in T))
    while Q:
        x=Q.popleft()
        if x not in alive or len(A[x])>1 or (x[0]=='v' and x[1] in T):continue
        alive.remove(x)
        for y in A[x]:
            A[y].remove(x)
            if len(A[y])<=1:Q.append(y)
        A[x].clear()
    live={u for u in w if ('v',u) in alive}
    junction=set(T)|{u for u in live if len(A[('v',u)])>=3}
    bundles=[];high=[]
    for i,(vs,ids,cyc) in enumerate(blocks):
        b=('b',i)
        if b not in alive:
            for j in ids:B=materialize(E[j],2 if cyc else 1,w,B)
            continue
        rel={x[1] for x in A[b]};assert len(rel)>=2
        if not cyc:
            assert len(rel)==2 and len(ids)==1
            bundles.append((vs[0],vs[1],[E[ids[0]]]))
            continue
        rr=[j for j,x in enumerate(vs) if x in rel];arc=[]
        for q,a in enumerate(rr):
            z=rr[(q+1)%len(rr)];length=(z-a)%len(vs)
            assert length
            if length==1:arc.append(E[ids[a]])
            else:
                for k in range(length):B=materialize(E[ids[(a+k)%len(vs)]],2,w,B)
                arc.append(e(vs[a],vs[z]))
        if len(rel)==2:
            u,v=sorted(rel);bundles.append((u,v,arc))
        else:
            junction|=rel;high.extend(arc)
    # Freeze all removed vertices, after realizing every relevant annotation.
    for u in list(w):
        if u not in live:B=plus(B,one(w.pop(u)))
    # Every remaining unmarked nonjunction is degree two among series bundles.
    adj=defaultdict(list)
    for i,(u,v,es) in enumerate(bundles):
        adj[u].append(i);adj[v].append(i)
    for u in live-junction:assert len(adj[u])==2,(u,adj[u],w,blocks,T)
    done=set();out=list(high)
    for st in sorted(junction):
        for j0 in adj[st]:
            if j0 in done:continue
            j=j0;x=st;verts=[x];seg=[]
            while True:
                assert j not in done;done.add(j)
                u,v,es=bundles[j];assert x in (u,v)
                y=v if x==u else u
                seg.append(es);verts.append(y)
                if y in junction:break
                j,=[h for h in adj[y] if h!=j];x=y
            caps=[len(es) for es in seg];c=min(caps);tab={}
            for l in range(c,4):
                p=l-c
                ell=[min(3,caps[i]+min([p]+caps[:i]+caps[i+1:])) for i in range(len(caps))]
                val={u:(w[u] if u not in (verts[0],verts[-1]) else 0) for u in verts}
                frozen=Z
                for es,Ls in zip(seg,ell):
                    for ed in es:frozen=materialize(ed,Ls,val,frozen)
                aa=bb=0;run=[verts[0]]
                def addrun(run,frozen,aa,bb):
                    W=sum(val[u] for u in run)
                    if verts[0] in run:aa+=W
                    elif verts[-1] in run:bb+=W
                    else:frozen=plus(frozen,one(W))
                    return frozen,aa,bb
                for i,Ls in enumerate(ell):
                    if Ls==3:run.append(verts[i+1])
                    else:frozen,aa,bb=addrun(run,frozen,aa,bb);run=[verts[i+1]]
                frozen,aa,bb=addrun(run,frozen,aa,bb)
                tab[l]=(aa,bb,frozen)
            out.append(e(verts[0],verts[-1],tab))
            if c==2:out.append(e(verts[0],verts[-1]))
    assert len(done)==len(bundles)
    nw={u:w[u] for u in junction}
    assert all(u in nw and v in nw for u,v,_ in out)
    assert all(rep[u] in nw for u in rep if rep[u] in T)
    if T:assert len(nw)<=10*len(T) and len(out)<=20*len(T)
    else:assert not nw and not out
    return nw,out,B,rep

def mapedges(E,rep):return [e(rep[u],rep[v],tab) for u,v,tab in E if rep[u]!=rep[v]]

def test_nested(rng,count):
    for _ in range(count):
        n=rng.randrange(1,9);V=list(range(n));w={u:rng.randrange(0,6) for u in V}
        E=[e(u,v) for u,v in combinations(V,2) for _ in range(rng.choices([0,1,2,3],[6,4,1,1])[0])]
        T=set(rng.sample(V,rng.randrange(n+1)))
        Q=[e(*rng.sample(list(T),2)) for _ in range(rng.randrange(8))] if len(T)>=2 else []
        cut=rng.randrange(len(Q)+1);Q1,Q2=Q[:cut],Q[cut:]
        F= evaluate(w,E+Q,Z)
        w1,E1,B1,mp1=reduce(w,E,T,Z)
        Q11,Q22=mapedges(Q1,mp1),mapedges(Q2,mp1)
        assert evaluate(w1,E1+Q11+Q22,B1)==F
        T2={u for x in Q22 for u in x[:2]}
        w2,E2,B2,mp2=reduce(w1,E1+Q11,T2,B1)
        Q222=mapedges(Q22,mp2)
        assert evaluate(w2,E2+Q222,B2)==F
        w3,E3,B3,_=reduce(w2,E2+Q222,set(),B2)
        assert not w3 and not E3 and B3==F

def test_chains():
    import itertools
    N=0
    for s in range(1,7):
        for caps in itertools.product((1,2),repeat=s):
            w={i:i+1 for i in range(s+1)};E=[e(i,i+1) for i,c in enumerate(caps) for _ in range(c)]
            w1,E1,B1,mp=reduce(w,E,{0,s},Z)
            for p in range(4):
                X=[e(0,s) for i in range(p)]
                got=evaluate(w1,E1+mapedges(X,mp),B1);want=evaluate(w,E+X,Z)
                assert got==want,(caps,p,got,want)
                N+=1
    return N

def offline(w,initial,ops):
    # Query after each operation, lifetimes [start,end). Static current graph
    # as annotated compact graph, unresolved lifetimes with physical edge identity
    q=len(ops);life=[];cur={tuple(sorted(uv)):0 for uv in initial}
    for t,(u,v) in enumerate(ops):
        uv=tuple(sorted((u,v)))
        if uv in cur:
            s=cur.pop(uv)
            if s<t:life.append((uv[0],uv[1],s,t))
        else:cur[uv]=t
    for uv,s in cur.items():
        if s<q:life.append((uv[0],uv[1],s,q))
    out=[]
    def solve(l,r,w,E,B,rows):
        static=list(E);remain=[]
        for u,v,a,b in rows:
            if max(a,l)>=min(b,r):continue
            if a<=l and r<=b:static.append(e(u,v))
            else:remain.append((u,v,a,b))
        T={z for u,v,_,_ in remain for z in (u,v)}
        nw,ne,nb,mp=reduce(w,static,T,B)
        if r-l==1:
            assert not remain and not nw and not ne
            out.append(nb);return
        rr=[(mp[u],mp[v],a,b) for u,v,a,b in remain if mp[u]!=mp[v]]
        mid=(l+r)//2
        solve(l,mid,nw,ne,nb,rr);solve(mid,r,nw,ne,nb,rr)
    solve(0,q,w,[],Z,life);return out

def test_offline(rng,rounds):
    qtot=0
    for _ in range(rounds):
        n=rng.randrange(2,9);V=list(range(n));w={v:rng.randrange(6) for v in V}
        poss=list(combinations(V,2));initial={x for x in poss if rng.random()<.4}
        ops=[rng.choice(poss) for _ in range(rng.randrange(1,21))]
        E=set(initial);want=[]
        for uv in ops:
            E.symmetric_difference_update([uv]);want.append(evaluate(w,[e(*uv) for uv in E],Z))
        got=offline(w,initial,ops)
        assert got==want,(n,w,initial,ops,got,want)
        qtot+=len(ops)
    return qtot

def main():
    rng=Random(310626)
    n=test_chains();print("All bridge/double-edge chains and exterior connectivities:",n)
    test_nested(rng,2600);print("Nested annotated reductions with arbitrary added edges:",2600)
    q=test_offline(rng,550);print("Actual offline recursion sequences:",550,"time leaves:",q)
    print("PASS: component count, maximum weight, squared-weight sum, exact hidden-state composition")
if __name__=='__main__':main()
