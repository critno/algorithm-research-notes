"""Exact tiny test of the upward sweep. No third-party libraries.
Brute-force cuts replace maxflow. Tree walks replace the online alias index.
Light scans are compared with full scans, including after port relocation.
"""
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations,product
import random,argparse

def key(a,b):
    return min(a,b),max(a,b)

def add(g,a,b,w):
    if a!=b and w: g[key(a,b)]+=w

def cost(g,S):
    return sum(w for (a,b),w in g.items() if (a in S)!=(b in S))

def best(g,V,s,t):
    L=sorted(set(V)-{s,t})
    res=None
    for m in range(1<<len(L)):
        S={s}|{a for i,a in enumerate(L) if m>>i&1}
        z=cost(g,S),len(S),S
        if res is None or z[:2]<res[:2]: res=z
    return res[0],res[2]

def quotient(g,f):
    h=defaultdict(int)
    for (a,b),w in g.items():
        if a in f and b in f: add(h,f[a],f[b],w)
    return h

def route(T,x):
    d={}
    for y in T[x]:
        stack=[(y,x)]
        while stack:
            a,p=stack.pop()
            d[a]=y
            stack.extend((b,a) for b in T[a] if b!=p)
    return d

def link(T,a,b,w):
    T[a][b]=T[b][a]=w

def expand(T,B,x,parts,edges,attach):
    old=T.pop(x)
    del B[x]
    B.update(parts)
    T.update({v:{} for v in parts})
    for a,b,w in edges: link(T,a,b,w)
    for b,w in old.items():
        del T[b][x]
        link(T,b,attach[b],w)

def oracle(g,V,h):
    T={0:{}}
    B={0:set(V)}
    while True:
        x=next((a for a,X in B.items() if len(X&set(range(h)))>1),None)
        if x is None: break
        s,t=sorted(B[x]&set(range(h)))[:2]
        r=route(T,x)
        p={b:max(V)+1+i for i,b in enumerate(T[x])}
        f={v:(v if a==x else p[r[a]]) for a,X in B.items() for v in X}
        w,S=best(quotient(g,f),set(f.values()),s,t)
        expand(T,B,x,{s:B[x]&S,t:B[x]-S},[(s,t,w)],{b:s if p[b] in S else t for b in p})
    for a in T:
        assert a in B[a]
        r=route(T,a)
        for b,w in T[a].items():
            X=set().union(*(B[u] for u in r if r[u]==b))
            assert cost(g,X)==w==best(g,V,a,b)[0]
    return T,{v:a for a,X in B.items() for v in X}

def classes(V,eq):
    R=set(V)
    while R:
        a=min(R)
        X={b for b in R if a==b or eq(a,b)}
        R-=X
        yield X

def sweep(V,g,rng):
    if len(V)<2: return [0]*6
    lam={key(a,b):best(g,V,a,b)[0] for a,b in combinations(V,2)}
    L={p:w*F(rng.randint(99,100),100) for p,w in lam.items()}
    for z in V:
        for a,b in combinations(V-{z},2):
            L[key(a,b)]=max(L[key(a,b)],min(L[key(a,z)],L[key(z,b)]))
    assert all(99*w<=100*L[p]<=100*w for p,w in lam.items())
    levels=[0]
    while True:
        x=min((w for w in L.values() if 100*w>99*levels[-1]),default=None)
        if x is None: break
        levels.append(max(x,2*levels[-1]))
    T={0:{}}
    B={0:set(V)}
    adj={u:[] for u in V}
    for (u,v),w in g.items():
        adj[u].append((v,w))
        adj[v].append((u,w))
    pp={0:defaultdict(int)}
    stats=[0]*6
    for z in levels[1:]:
        for x in list(T):
            C=B[x]
            U=sorted(classes(C,lambda a,b:L[key(a,b)]>z),key=lambda b:-len(b))
            h=len(U)
            if h<2: continue
            d=route(T,x)
            ports={b:h+i for i,b in enumerate(T[x])}
            f={v:i for i,D in enumerate(U) for v in D}
            f.update({v:ports[d[a]] for a,D in B.items() if a!=x for v in D})
            q=defaultdict(int)
            degree={ports[b]:w for b,w in T[x].items()}
            for (a,b),w in pp[x].items():
                add(q,ports[a],ports[b],w)
                degree[ports[a]]-=w
                degree[ports[b]]-=w
            for i in range(1,h):
                for u in U[i]:
                    for v,w in adj[u]:
                        stats[2]+=1
                        j=f[v]
                        if j>=h: degree[j]-=w
                        if j==0 or i<j: add(q,i,j,w)
            for j,w in degree.items():
                assert w>=0
                add(q,0,j,w)
            assert q==quotient(g,f)
            stats[0]+=1
            stats[1]+=h-1
            stats[3]+=len(ports)
            stats[4]+=len(pp[x])
            stats[5]=max(stats[5],len(ports))
            H,pmap=oracle(q,set(f.values()),h)
            def linked(a,b):
                R={a}
                todo=[a]
                while todo:
                    v=todo.pop()
                    for y,w in H[v].items():
                        if w>z and y not in R:
                            todo.append(y)
                            R.add(y)
                return b in R
            blocks=list(classes(range(h),linked))
            parts={min(set.union(*(U[i] for i in J))):set.union(*(U[i] for i in J)) for J in blocks}
            pi={i:min(P) for P in parts.values() for i in range(h) if U[i]<=P}
            edges=[(pi[a],pi[b],w) for a in H for b,w in H[a].items() if a<b and w<=z]
            attach={b:pi[pmap[j]] for b,j in ports.items()}
            H2={-1-b:{} for b in ports}
            H2.update({a:{} for a in parts})
            for a,b,w in edges: link(H2,a,b,w)
            for b,u in attach.items(): link(H2,-1-b,u,1)
            center=dict(pi)
            center.update({j:-1-b for b,j in ports.items()})
            pp.pop(x)
            for a in parts:
                r=route(H2,a)
                proxy={i:(r[u] if r[u]>=0 else -r[u]-1) for i,u in center.items() if u!=a}
                pp[a]=quotient(q,proxy)
            for b,y in attach.items():
                pp[b]=quotient(pp[b],{a:y if a==x else a for a in T[b]})
            expand(T,B,x,parts,edges,attach)
        loc={v:a for a,X in B.items() for v in X}
        for (a,b),w in lam.items():
            assert (loc[a]==loc[b])==(w>z)
        for a in T:
            D=route(T,a)
            for b,w in T[a].items():
                X={v for v in V-B[a] if D[loc[v]]==b}
                assert cost(g,X)==w
                assert all(lam[key(i,j)]==w for i in B[a] for j in B[b])
            assert pp[a]==quotient(g,{v:D[loc[v]] for v in V-B[a]})
    assert len(T)==len(V)
    assert stats[1]<=2*(len(V)-1)
    assert stats[2]<=4*len(g)*(len(V).bit_length()-1)
    return stats

def run(n,g,rng):
    V=set(range(n))
    g={e:w for e,w in g.items() if w}
    def reachable(a,b):
        R={a}
        for _ in V:
            for x,y in g:
                if x in R or y in R: R.update((x,y))
        return b in R
    out=[0]*6
    for C in classes(V,reachable):
        z=sweep(C,{e:w for e,w in g.items() if set(e)<=C},rng)
        for i,v in enumerate(z): out[i]=max(out[i],v) if i==5 else out[i]+v
    return out

def main():
    if not __debug__: raise RuntimeError('Assertions required')
    ap=argparse.ArgumentParser()
    ap.add_argument('--seed',type=int,default=7120206)
    ap.add_argument('--random',type=int,default=320)
    a=ap.parse_args()
    rng=random.Random(a.seed)
    total=[0]*6
    count=0
    def test(n,g):
        nonlocal count
        z=run(n,g,rng)
        for i,v in enumerate(z): total[i]=max(total[i],v) if i==5 else total[i]+v
        count+=1
    for ws in product((0,1,3,17),repeat=6):
        test(4,dict(zip(combinations(range(4),2),ws)))
    for _ in range(a.random):
        n=rng.randint(3,8)
        g={}
        for u,v in combinations(range(n),2):
            if rng.randrange(3):
                g[u,v]=rng.choice((F(2)**rng.randrange(-42,43),F(1,3),F(1),F(1001,1000),F(7,13)))
        test(n,g)
    r=5
    g=defaultdict(int)
    for i in range(r):
        add(g,0,i+1,3)
        add(g,0,r+1+i,16<<i)
        add(g,i+1,r+1+i,F(1,8))
        for j in (1,2): add(g,i+1,1+(i+j)%r,1)
    stress=run(2*r+1,g,rng)
    assert stress[4]>=2*r*(r//2)
    print('seed',a.seed,'cases',count,'random',a.random)
    print('events sum(h-1) light_scans sum(d) sum(p) max(d)',*total)
    print('cyclic-frontier r=5',*stress)
    for r in (16,64,256,1024):
        print('analytic only: r',r,'N',7*r+1,'guaranteed proxy-pair records at least',2*r*(r//2))
    print('PASS')

if __name__=='__main__': main()
