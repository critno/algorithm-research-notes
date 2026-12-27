"""Exact small-instance audit of the batch update, using Python 3 and NetworkX.
This is not the fast subroutine: simplex, Bellman-Ford and enumeration are used.
Example: python check_batches.py --random 500
"""
from fractions import Fraction as F
from itertools import combinations, product
from collections import Counter, defaultdict
from copy import deepcopy
import argparse
import random
import networkx as nx

def edge(a,b):
    return (min(a,b), max(a,b))

class Box:
    def __init__(self, i, kids=(), links=()):
        self.i=i
        self.kids=list(kids)
        self.links=list(links)  # consecutive cycle edges, including the wrap
        self.v=frozenset().union(*(k.v for k in kids)) if kids else frozenset([i])
        self.p=F(0)

    def nodes(self):
        yield self
        for x in self.kids:
            yield from x.nodes()

def allnodes(roots):
    return [u for r in roots for u in r.nodes()]

def slack(c, nodes, e):
    a,b=e
    return c[e]-sum((u.p for u in nodes if (a in u.v)!=(b in u.v)),F(0))

def verify(c, roots, pairs, opts, opt):
    nodes=allnodes(roots)
    assert all(not u.kids or (u.p>=0 and len(u.kids)%2 and len(u.kids)>=3) for u in nodes)
    assert len({v for r in roots for v in r.v})==sum(len(r.v) for r in roots)
    s={e:slack(c,nodes,e) for e in c}
    assert min(s.values(),default=0)>=0
    for u in nodes:
        for j,e in enumerate(u.links):
            assert s[e]==0
            assert any(a in u.kids[j].v and b in u.kids[(j+1)%len(u.kids)].v for a,b in (e,e[::-1]))
    assert all(s[e]==0 for e in pairs)
    hit=Counter(v for e in pairs for v in e)
    assert max(hit.values(),default=0)<=1
    for u in nodes:
        assert sum(a in u.v and b in u.v for a,b in pairs)==(len(u.v)-1)//2
    lo=sum(u.p for u in nodes)
    if opt is not None:
        assert lo<=opt
        if lo==opt:
            for mat in opts:
                assert all(s[e]==0 for e in mat)
                for u in nodes:
                    if u.p>0:
                        assert sum((a in u.v)!=(b in u.v) for a,b in mat)==1
        if 2*len(pairs)==len(hit)==sum(len(r.v) for r in roots):
            assert sum(c[e] for e in pairs)==opt==lo
    else:
        assert 2*len(pairs)<sum(len(r.v) for r in roots)

def mincirculation(c,roots,deep):
    """Clear input denominators, use exact integer tie breaking, recover primary prices."""
    nodes=allnodes(roots)
    here={v:u for u in roots for v in u.v}
    ext=[e for e in c if here[e[0]]!=here[e[1]]]
    used=nodes if deep else roots
    up={k:u for u in used for k in u.kids if deep}
    den=max([u.p.denominator for u in nodes]+[1])
    big=2*(len(here)+len(ext)+1)
    g=nx.MultiDiGraph()
    o=(-1,0)
    g.add_node(o,demand=0)
    arcs=[]
    mult=4**(len(ext)+1)
    def add(a,b,l,h,w,tie=0,tag=None):
        z=F(w)*den
        assert z.denominator==1
        key=g.add_edge(a,b,capacity=h-l,weight=int(z)*mult+tie)
        g.nodes[a]['demand']=g.nodes[a].get('demand',0)+l
        g.nodes[b]['demand']=g.nodes[b].get('demand',0)-l
        arcs.append((a,b,key,l,h,int(z),tag))
    for u in used:
        for side in [1,-1]:
            a=(up[u].i,side) if u in up else o
            b=(u.i,side)
            if side<0: a,b=b,a
            add(a,b,int(u not in up),1,0)
            if u.kids:
                add(a,b,0,big,u.p)
    for i,e in enumerate(ext):
        a,b=e
        cost=slack(c,nodes,e)
        for x,y in [(a,b),(b,a)]:
            add((x if deep else here[x].i,1),(y if deep else here[y].i,-1),0,big,cost,4**i,e)
    try:
        _,fl=nx.network_simplex(g)
    except nx.NetworkXUnfeasible:
        return None
    res=nx.MultiDiGraph()
    res.add_nodes_from(g)
    X=defaultdict(F)
    for a,b,key,l,h,w,tag in arcs:
        t=fl[a][b][key]+l
        if t<h: res.add_edge(a,b,weight=w)
        if t>l: res.add_edge(b,a,weight=-w)
        if tag is not None and t:
            assert t<h
            X[tag]+=F(t,2)
    for v in g:
        res.add_edge('source',v,weight=0)
    dist=nx.single_source_bellman_ford_path_length(res,'source')
    d={u:sum((t for (a,b),t in X.items() if a in u.v or b in u.v),F(0)) for u in used}
    shift={}
    for u in used:
        p=up.get(u)
        z=dist[(u.i,1)]-dist[(u.i,-1)]
        if p: z-=dist[(p.i,1)]-dist[(p.i,-1)]
        w=F(z,2*den)
        if p:
            if d[u]<1: w=0
            assert w>=0
        else:
            assert d[u]>=1
        if u.kids:
            assert w<=u.p and (d[u]<=1 or w==u.p)
        else:
            assert d[u]<=1
        shift[u]=w
    if deep:
        for u in nodes:
            if d[u]!=1 or (u in up and d[up[u]]==1): continue
            chain=[u]
            while True:
                k=next((v for v in chain[-1].kids if d[v]==1),None)
                if k is None: break
                chain.append(k)
            rem=sum(shift[k] for k in chain)
            for k in chain:
                shift[k]=min(rem,k.p) if k.kids else rem
                rem-=shift[k]
            assert rem==0
        for u in nodes:
            if d[u]==1 and any(shift[k]>0 for k in u.kids): assert shift[u]==u.p
    for u in used: u.p-=shift[u]
    assert all(slack(c,nodes,e)==0 for e in X)
    return X,d,shift

def batch(c, forest, deep, stats):
    roots=deepcopy(forest)
    old=allnodes(roots)
    n=sum(len(u.v) for u in roots)
    b0=len(old)-n
    res=mincirculation(c,roots,deep)
    if res is None: return None
    X,d,w=res
    new=[]
    matched=[]
    opened=0
    gaps=0
    def split(u):
        nonlocal opened,gaps
        assert d[u]>=1
        release=d[u]>1 or (deep and any(w[k]>0 for k in u.nodes() if k!=u))
        if not release:
            new.append(u)
            return
        assert u.p==0 and u.kids
        opened+=1
        if d[u]==1: stats['pass_through']+=1
        if not deep:
            e=next(e for e in X if e[0] in u.v or e[1] in u.v)
            matched.append(e)
            a=next(x for x in e if x in u.v)
            j=next(i for i,k in enumerate(u.kids) if a in k.v)
            new.extend(u.kids)
            for t in range(1,len(u.kids),2):
                matched.append(u.links[(j+t)%len(u.kids)])
            return
        occ=[i for i,k in enumerate(u.kids) if d[k]]
        assert all(d[u.kids[i]]>=1 for i in occ)
        a=len(u.kids)
        for i,j in zip(occ,occ[1:]+[occ[0]+a]):
            split(u.kids[i])
            for t in range(i+1,j): new.append(u.kids[t%a])
            for t in range(i+1,j-1,2): matched.append(u.links[t%a])
            gaps+=(j-i-1)%2
    for u in roots: split(u)
    loc={v:u for u in new for v in u.v}
    assert len(loc)==n
    if not deep:
        high=set().union(*(u.v for u in roots if d[u]>1))
        for e,t in X.items():
            if any(v in high for v in e):
                assert t==1
                assert sum(v in high for v in e)==1
        gaps=int(sum(d[u]-1 for u in roots))
    else: high=set()
    cyc=nx.Graph()
    for e,t in X.items():
        a,b=e
        if t==1:
            if a not in high and b not in high: matched.append(e)
        else:
            assert t==F(1,2) and not cyc.has_edge(loc[a],loc[b])
            cyc.add_edge(loc[a],loc[b],label=e)
    assert all(v==2 for _,v in cyc.degree())
    out=[u for u in new if u not in cyc]
    count=0
    nxt=max(x.i for x in old)+1
    for z in nx.cycle_basis(cyc):
        assert len(z)%2==1
        links=[cyc[a][b]['label'] for a,b in zip(z,z[1:]+z[:1])]
        out.append(Box(nxt+count,z,links))
        count+=1
    pairs=matched[:]
    def fill(u,v):
        if not u.kids: return
        j=next(i for i,k in enumerate(u.kids) if v in k.v)
        a=len(u.kids)
        fill(u.kids[j],v)
        for t in range(1,a,2):
            e=u.links[(j+t)%a]
            pairs.append(e)
            for l in (t,t+1):
                k=u.kids[(j+l)%a]
                fill(k,next(x for x in e if x in k.v))
    for u in out:
        hits=[x for e in matched for x in e if x in u.v]
        assert len(hits)<=1
        fill(u,hits[0] if hits else min(u.v))
    free=n-2*len(pairs)
    exc=sum(d[u]-1 for u in roots)
    assert free==count+gaps and gaps<=exc
    assert len(allnodes(out))-n==b0+count-opened
    if deep: assert opened<=sum(len(u.v) for u in roots)
    key='port' if deep else 'plain'
    stats[key+'_steps']+=1
    stats[key+'_opened']+=opened
    stats[key+'_gaps']+=gaps
    stats[key+'_cycles']+=count
    return out,pairs,(opened+gaps,free,opened,count,gaps)

def enumerate_opt(n,c):
    def gen(vs):
        if not vs:
            yield ()
            return
        u=min(vs)
        for v in sorted(vs-{u}):
            e=edge(u,v)
            if e in c:
                for p in gen(vs-{u,v}): yield (e,)+p
    best=None
    opts=[]
    for p in gen(set(range(n))):
        val=sum(c[e] for e in p)
        if best is None or val<best: best=val;opts=[p]
        elif best==val: opts.append(p)
    return opts,best

def audit(n,c,stats,rounds=6,verbose=False,known=None):
    opts,opt=enumerate_opt(n,c) if known is None else ([],known)
    stats['inputs']+=1
    roots=[Box(i) for i in range(n)]
    for j in range(rounds):
        candidates=[]
        for deep in [False,True]:
            a=batch(c,roots,deep,stats)
            if a is None:
                assert opt is None
                stats['infeasibility']+=1
                return
            r,p,z=a
            verify(c,r,p,opts,opt)
            candidates.append(a)
        if verbose: print(' round',j+1, [a[2] for a in candidates])
        if candidates[0][2][1]>candidates[1][2][1]: stats['port_better_free']+=1
        if candidates[0][2][0]>candidates[1][2][0]: stats['port_better_score']+=1
        if any(a[2][1]==0 for a in candidates):
            stats['complete']+=1
            return
        roots=min(candidates,key=lambda a:a[2][:2])[0]
    stats['needs_finish']+=1

def triangles(q=4):
    return {e:0 for i in range(q) for e in combinations(range(3*i,3*i+3),2)}

def example():
    c=triangles()
    for i in (3,6,9): c[0,i]=1
    c[1,6]=2
    c[2,9]=2
    c[3,6]=c[3,9]=c[6,9]=20
    return c

def tree_example(a):
    # Two ternary hierarchies, with signed additive vertex potentials.
    n=2*3**a
    phi=[v%7-4 for v in range(n)]
    c={}
    for u,v in combinations(range(n),2):
        j=0
        while j<a and u//(3**(j+1))!=v//(3**(j+1)): j+=1
        c[u,v]=j+phi[u]+phi[v]
    return n,c

def congestion(r):
    # r centres, r forced partners, r leaves in expensive pairs.
    c=triangles(3*r)
    for i in range(r):
        c[3*i,3*(r+i)]=1
        for j in range(r): c[3*i,3*(2*r+j)]=i+1
    for j in range(0,r,2): c[3*(2*r+j),3*(2*r+j+1)]=4*r
    n=9*r
    opt=r+2*r*r
    s=Counter()
    f=[Box(i) for i in range(n)]
    f,p,st=batch(c,f,False,s)
    verify(c,f,p,[],opt)
    assert st[1]==3*r
    a,b,z=batch(c,f,True,s)
    verify(c,a,b,[],opt)
    assert z[1]==0
    for j in range(r):
        f,p,st=batch(c,f,False,s)
        verify(c,f,p,[],opt)
        assert st==(r+1,r,1,0,r)
    f,p,st=batch(c,f,False,s)
    verify(c,f,p,[],opt)
    assert st[1]==0
    print('congestion r=',r,'plain rounds',r+2,'port rounds',2,'cost',opt)

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--random',type=int,default=300)
    ap.add_argument('--seed',type=int,default=91273)
    args=ap.parse_args()
    r=random.Random(args.seed)
    stats=Counter()
    print('Each tuple = (opened + gaps, free, opened, new cycles, gaps); plain, port')
    audit(12,example(),stats,verbose=True)
    for a in [1,2,3]:
        n,c=tree_example(a)
        val=sum(v%7-4 for v in range(n))+sum((j-1)*2*3**(a-j) for j in range(1,a+1))+a
        audit(n,c,stats,verbose=True,known=val)
    for size in (2,4,8,16): congestion(size)
    for m in range(64):
        c={e:(m>>i)&1 for i,e in enumerate(combinations(range(4),2))}
        audit(4,c,stats)
    for i in range(args.random):
        if i%2==0:
            n=r.choice([4,6,8,10])
            c={e:r.randrange(-4,5) for e in combinations(range(n),2) if r.random()<0.65}
        else:
            n=12
            c=triangles()
            for a,b in combinations(range(n),2):
                if a//3!=b//3 and r.random()<.26: c[a,b]=r.randint(1,24)
        audit(n,c,stats)
    print('All assertions passed.',dict(sorted(stats.items())))

if __name__=='__main__':
    main()
