"""Brute checks for bridge and inclusion-minimal cut-pair annotations.
Reuses brute static cut partition/cactus block extraction from test_composable.
"""
from itertools import combinations,product
from collections import defaultdict,deque
from random import Random
from test_composable import lambdas,find_blocks

BLANK={i:(0,0,0) for i in (1,2,3)}
REAL={1:(1,0,0),2:(0,0,1),3:(0,0,0)}
def e(u,v,t=REAL):return (u,v,t)
def C2(n):return n*(n-1)//2
def add(A,B):return (A[0]+B[0],A[1]+B[1])
def consume(ed,l,F):
    b,c,s=ed[2][l];return add(F,(b,c)),s

def cut_contract(V,E,F):
    L=lambdas(V,E);rep={u:min(v for v in V if L[u,v]==3) for u in V}
    edges=[]
    for u,v,t in E:
        u,v=rep[u],rep[v];ed=e(u,v,t)
        if u==v:
            F,s=consume(ed,3,F);assert not s
        else:edges.append(ed)
    return set(rep.values()),edges,F,rep

def evaluate(V,E,F):
    V,E,F,_=cut_contract(V,E,F)
    for vs,ids,cyc in find_blocks(V,E):
        S=0
        for j in ids:F,s=consume(E[j],2 if cyc else 1,F);S+=s
        if cyc:F=add(F,(0,C2(S)))
        else:assert not S
    return F

def reduce(V,E,T,F):
    V,E,F,rep=cut_contract(V,E,F);T={rep[t] for t in T}
    blocks=find_blocks(V,E);A=defaultdict(set)
    for u in V:A[('v',u)]
    for i,(vs,ids,cyc) in enumerate(blocks):
        for u in vs:A[('b',i)].add(('v',u));A[('v',u)].add(('b',i))
    alive=set(A);Q=deque(x for x in alive if len(A[x])<=1 and not(x[0]=='v' and x[1] in T))
    while Q:
        x=Q.popleft()
        if x not in alive or len(A[x])>1 or (x[0]=='v' and x[1] in T):continue
        alive.remove(x)
        for y in A[x]:
            A[y].remove(x)
            if len(A[y])<=1:Q.append(y)
        A[x].clear()
    live={u for u in V if ('v',u) in alive};junction=set(T)|{u for u in live if len(A[('v',u)])>=3}
    bundles=[];high=[]
    for i,(vs,ids,cyc) in enumerate(blocks):
        b=('b',i)
        if b not in alive:
            S=0
            for j in ids:F,s=consume(E[j],2 if cyc else 1,F);S+=s
            if cyc:F=add(F,(0,C2(S)))
            else:assert not S
            continue
        rel={x[1] for x in A[b]};assert len(rel)>=2
        if not cyc:
            bundles.append((vs[0],vs[1],[E[ids[0]]]))
            continue
        rr=[j for j,x in enumerate(vs) if x in rel];arc=[]
        for q,a in enumerate(rr):
            z=rr[(q+1)%len(rr)];length=(z-a)%len(vs);assert length
            if length==1:arc.append(E[ids[a]])
            else:
                S=0
                for k in range(length):F,s=consume(E[ids[(a+k)%len(vs)]],2,F);S+=s
                arc.append(e(vs[a],vs[z],{2:(0,0,S),3:(0,C2(S),0)}))
        if len(rel)==2:
            u,v=sorted(rel);bundles.append((u,v,arc))
        else:
            junction|=rel;high.extend(arc)
    adj=defaultdict(list)
    for i,(u,v,es) in enumerate(bundles):adj[u].append(i);adj[v].append(i)
    assert all(len(adj[u])==2 for u in live-junction)
    done=set();out=high[:]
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
                frozen=(0,0);S=0
                for es,Ls in zip(seg,ell):
                    ss=0
                    for ed in es:frozen,z=consume(ed,Ls,frozen);ss+=z
                    if len(es)==2:
                        if Ls==2:frozen=add(frozen,(0,C2(ss)))
                        else:assert not ss
                    else:
                        if Ls==2:S+=ss
                        else:assert not ss
                if c==1 and l==2:tab[l]=frozen+(S,)
                elif c==1 and l==3:tab[l]=add(frozen,(0,C2(S)))+(0,)
                else:
                    assert not S;tab[l]=frozen+(0,)
            out.append(e(verts[0],verts[-1],tab))
            if c==2:out.append(e(verts[0],verts[-1],BLANK))
    assert len(done)==len(bundles)
    return junction,out,F,rep

def cc(V,E,deleted):
    p={v:v for v in V}
    def find(u):
        while p[u]!=u:u=p[u]
        return u
    k=len(V)
    for j,(u,v,_) in enumerate(E):
        if j in deleted:continue
        a,b=find(u),find(v)
        if a!=b:p[b]=a;k-=1
    return k
def brute(V,E):
    k=cc(V,E,set())
    bridges={j for j in range(len(E)) if cc(V,E,{j})>k}
    pairs=sum(cc(V,E,{i,j})>k for i,j in combinations([j for j in range(len(E)) if j not in bridges],2))
    return len(bridges),pairs

def mapedges(E,rep):return [e(rep[u],rep[v],t) for u,v,t in E if rep[u]!=rep[v]]

def chains():
    N=0
    for s in range(1,7):
        for caps in product((1,2),repeat=s):
            V=set(range(s+1));E=[e(i,i+1) for i,c in enumerate(caps) for _ in range(c)]
            v1,E1,B1,mp=reduce(V,E,{0,s},(0,0))
            for p in range(4):
                X=[e(0,s) for _ in range(p)]
                got=evaluate(v1,E1+mapedges(X,mp),B1);want=brute(V,E+X)
                assert got==want,(caps,p,got,want)
                N+=1
    return N

def nested(rng,count):
    for _ in range(count):
        n=rng.randrange(1,9);V=set(range(n));vv=list(V)
        E=[e(u,v) for u,v in combinations(vv,2) for k in range(rng.choices([0,1,2,3],[8,4,2,1])[0])]
        T=set(rng.sample(vv,rng.randrange(n+1)))
        Q=[e(*rng.sample(list(T),2)) for j in range(rng.randrange(8))] if len(T)>=2 else []
        cut=rng.randrange(len(Q)+1);Q1,Q2=Q[:cut],Q[cut:]
        want=brute(V,E+Q)
        v1,E1,B1,mp1=reduce(V,E,T,(0,0));Q11,Q22=mapedges(Q1,mp1),mapedges(Q2,mp1)
        got=evaluate(v1,E1+Q11+Q22,B1)
        assert got==want,(V,E,Q,got,want)
        T2={u for x in Q22 for u in x[:2]}
        v2,E2,B2,mp2=reduce(v1,E1+Q11,T2,B1);Q222=mapedges(Q22,mp2)
        got=evaluate(v2,E2+Q222,B2);assert got==want,('nested',V,E,Q,got,want)
        v3,E3,B3,mp3=reduce(v2,E2+Q222,set(),B2);assert not v3 and not E3 and B3==want

def offline(V,initial,ops):
    q=len(ops);life=[];cur={uv:0 for uv in initial}
    for t,uv in enumerate(ops):
        if uv in cur:
            s=cur.pop(uv)
            if s<t:life.append((*uv,s,t))
        else:cur[uv]=t
    for uv,s in cur.items():
        if s<q:life.append((*uv,s,q))
    out=[]
    def solve(l,r,V,E,B,rows):
        static=E[:];remain=[]
        for u,v,a,b in rows:
            if max(a,l)>=min(b,r):continue
            if a<=l and r<=b:static.append(e(u,v))
            else:remain.append((u,v,a,b))
        T={z for u,v,a,b in remain for z in (u,v)}
        nv,ne,nb,mp=reduce(V,static,T,B)
        if r-l==1:
            assert not remain and not nv and not ne;out.append(nb);return
        rem=[(mp[u],mp[v],a,b) for u,v,a,b in remain if mp[u]!=mp[v]]
        mid=(l+r)//2;solve(l,mid,nv,ne,nb,rem);solve(mid,r,nv,ne,nb,rem)
    solve(0,q,V,[],(0,0),life);return out

def offline_trials(rng,rounds):
    total=0
    for _ in range(rounds):
        n=rng.randrange(2,9);V=set(range(n))
        poss=list(combinations(sorted(V),2));initial={x for x in poss if rng.random()<.35}
        ops=[rng.choice(poss) for _ in range(rng.randrange(1,23))]
        E=set(initial);want=[]
        for uv in ops:
            E.symmetric_difference_update([uv]);want.append(brute(V,[e(*uv) for uv in E]))
        got=offline(V,initial,ops)
        assert got==want,(n,initial,ops,got,want)
        total+=len(ops)
    return total

if __name__=='__main__':
    rng=Random(123126)
    N=chains();print("All series chain/exterior states:",N)
    nested(rng,3000);print("Nested random annotated reductions:",3000)
    q=offline_trials(rng,650);print("Full offline sequences:",650,"time leaves:",q)
    print("PASS: exact bridges and minimal two-edge cut pairs, compared to individual/pair deletions")
