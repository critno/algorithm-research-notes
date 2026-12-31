#!/usr/bin/env python3
"""Exact finite checks of all five 4-cycle cases and local gradient algorithms.
Uses naive dense leaf products for small inputs; no asymptotic performance claim.
"""
from itertools import combinations,product
from math import isqrt
from random import Random

AL=((1,0,0,1),(0,0,1,1),(1,0,0,0),(0,0,0,1),(1,1,0,0),(-1,0,1,0),(0,1,0,-1))
BE=((1,0,0,1),(1,0,0,0),(0,1,0,-1),(-1,0,1,0),(0,0,0,1),(1,1,0,0),(0,0,1,1))
GA=((1,0,0,1),(0,0,1,-1),(0,1,0,1),(1,0,1,0),(-1,1,0,0),(0,0,0,1),(1,0,0,0))

def zmat(s):return [[0]*s for _ in range(s)]
def trans(A):return list(map(list,zip(*A)))
def mul(A,B):
    s=len(A); C=zmat(s)
    for i in range(s):
        for k,x in enumerate(A[i]):
            if x:
                for j,y in enumerate(B[k]):C[i][j]+=x*y
    return C

def coeff(tab,term,a,b):
    z=1
    for i,k in enumerate(reversed(term)):
        z*=tab[k][2*((a>>i)&1)+((b>>i)&1)]
    return z

def adj(A,B,E):return mul(E,trans(B)),mul(trans(A),E)

def tile_inputs(A,B,w,rr,cc,kk,s,power=1):
    X,Y=zmat(s),zmat(s); xa=[];yb=[]
    for i,j,e in A:
        if rr<=i<rr+s and kk<=j<kk+s:
            a,b=i-rr,j-kk;X[a][b]+=w[e]**power;xa.append((a,b,e))
    for i,j,e in B:
        if kk<=i<kk+s and cc<=j<cc+s:
            a,b=i-kk,j-cc;Y[a][b]+=w[e]**power;yb.append((a,b,e))
    return X,Y,xa,yb

def tile_forward(A,B,w,I,rr,cc,s,power=1):
    Z=zmat(s)
    for kk in range(0,I,s):
        X,Y,_,_=tile_inputs(A,B,w,rr,cc,kk,s,power);Q=mul(X,Y)
        for i,j in product(range(s),repeat=2):Z[i][j]+=Q[i][j]
    return Z

def tile_backward(A,B,w,I,rr,cc,s,E,g,power=1):
    for kk in range(0,I,s):
        X,Y,xa,yb=tile_inputs(A,B,w,rr,cc,kk,s,power);GX,GY=adj(X,Y,E)
        for a,b,e in xa:g[e]+=GX[a][b]*(1 if power==1 else 2*w[e])
        for a,b,e in yb:g[e]+=GY[a][b]*(1 if power==1 else 2*w[e])

def contract_tile(A,B,w,R,I,C,s,wedges,g):
    val=0
    for rr in range(0,R,s):
        for cc in range(0,C,s):
            Z=tile_forward(A,B,w,I,rr,cc,s);E=zmat(s)
            for i,j,e,f in wedges(rr,min(R,rr+s),cc,min(C,cc+s)):
                a,b=i-rr,j-cc; p=4*Z[a][b];val+=p*w[e]*w[f]
                g[e]+=p*w[f];g[f]+=p*w[e];E[a][b]+=4*w[e]*w[f]
            tile_backward(A,B,w,I,rr,cc,s,E,g)
    return val

def contract_stream(A,B,w,R,I,C,s,wedges,g):
    dim=max(R,I,C,s); d=0
    while (1<<d)*s<dim:d+=1
    val=0
    for term in product(range(7),repeat=d):
        X,Y=zmat(s),zmat(s)
        for i,j,e in A:
            a,x=divmod(i,s);b,y=divmod(j,s);X[x][y]+=coeff(AL,term,a,b)*w[e]
        for i,j,e in B:
            a,x=divmod(i,s);b,y=divmod(j,s);Y[x][y]+=coeff(BE,term,a,b)*w[e]
        Z=mul(X,Y);E=zmat(s)
        for i,j,e,f in wedges(0,R,0,C):
            a,x=divmod(i,s);b,y=divmod(j,s);c=4*coeff(GA,term,a,b);p=c*Z[x][y]
            val+=p*w[e]*w[f];g[e]+=p*w[f];g[f]+=p*w[e];E[x][y]+=c*w[e]*w[f]
        GX,GY=adj(X,Y,E)
        for i,j,e in A:
            a,x=divmod(i,s);b,y=divmod(j,s);g[e]+=coeff(AL,term,a,b)*GX[x][y]
        for i,j,e in B:
            a,x=divmod(i,s);b,y=divmod(j,s);g[e]+=coeff(BE,term,a,b)*GY[x][y]
    return val

def brute(n,edges,w):
    ed={tuple(sorted(e)):i for i,e in enumerate(edges)};g=[0]*len(w);val=0;counts=[0]*len(w)
    def handle(u,v):return ed.get(tuple(sorted((u,v))))
    for a,b,c,d in combinations(range(n),4):
        for path in [(a,b,c,d),(a,b,d,c),(a,c,b,d)]:
            es=[handle(path[i],path[(i+1)%4]) for i in range(4)]
            if None in es:continue
            p=1
            for e in es:p*=w[e]
            val+=4*p
            for i,e in enumerate(es):
                q=4
                for j,f in enumerate(es):
                    if j!=i:q*=w[f]
                g[e]+=q;counts[e]+=1
    return val,g,counts

def count(n,edges,w,D,s,mode):
    N=[{} for _ in range(n)]
    for e,(u,v) in enumerate(edges):N[u][v]=e;N[v][u]=e
    deg=list(map(len,N));L0=max(1,isqrt(D));H=[u for u in range(n) if deg[u]>D];S=[u for u in range(n) if deg[u]<=D]
    M=[u for u in S if deg[u]>L0];L=[u for u in S if deg[u]<=L0];hs,ls,ss=set(H),set(L),set(S)
    hi={u:i for i,u in enumerate(H)};K=len(H);Srank=lambda u:(deg[u],u);g=[0]*len(w);parts=[0]*5
    A=[(hi[u],hi[v],e) for u in H for v,e in N[u].items() if v in hs]
    # A: T and Q tiled, local chain adjoints.
    for rr in range(0,K,s):
        for cc in range(0,K,s):
            T=tile_forward(A,A,w,K,rr,cc,s);Q=tile_forward(A,A,w,K,rr,cc,s,2);ET,EQ=zmat(s),zmat(s)
            for i,j in product(range(min(s,K-rr)),range(min(s,K-cc))):
                if rr+i<cc+j:
                    parts[0]+=T[i][j]**2-Q[i][j];ET[i][j]=2*T[i][j];EQ[i][j]=-1
            tile_backward(A,A,w,K,rr,cc,s,ET,g);tile_backward(A,A,w,K,rr,cc,s,EQ,g,2)
    # B: one source and two wedge sweeps.
    for u in range(n):
        T=[0]*n;Q=[0]*n;touched=set()
        def wsource():
            for z,e in N[u].items():
                if z in ss:
                    for v,f in N[z].items():
                        if v>u:yield v,e,f
        for v,e,f in wsource():
            p=w[e]*w[f];T[v]+=p;Q[v]+=p*p;touched.add(v)
        for v in touched:parts[1]+=(1 if u in ss and v in ss else 2)*(T[v]**2-Q[v])
        for v,e,f in wsource():
            p=2*(1 if u in ss and v in ss else 2)*(T[v]-w[e]*w[f]);g[e]+=p*w[f];g[f]+=p*w[e]
    # C: mixed witness type, one high diagonal, contracting actual tiles.
    def wc(a,b,c,d):
        for z in S:
            for u,e in N[z].items():
                if u in hs and a<=hi[u]<b:
                    for v,f in N[z].items():
                        if v in hs and c<=hi[v]<d and u<v:yield hi[u],hi[v],e,f
    parts[2]+=contract_tile(A,A,w,K,K,K,s,wc,g)
    # D: two consecutive low L vertices.
    for e,(u,v) in enumerate(edges):
        if u not in ls or v not in ls:continue
        for h,f in N[u].items():
            if h not in hs:continue
            for hp,j in N[v].items():
                if hp not in hs or hp not in N[h]:continue
                ids=[e,f,j,N[h][hp]];p=4
                for ee in ids:p*=w[ee]
                parts[3]+=p
                for i,ee in enumerate(ids):
                    p=4
                    for k,jj in enumerate(ids):
                        if i!=k:p*=w[jj]
                    g[ee]+=p
    # E: degree buckets and panel/tiling; orientation by larger degree+ID.
    for level in sorted(set(deg[u].bit_length() for u in M)):
        bucket=[u for u in M if deg[u].bit_length()==level]
        # Force both branches in finite tests; asymptotic proof sets cutoff.
        use_stream=(mode==0 or (mode==2 and level%2==0))
        step=max(1,K) if use_stream else max(1,len(bucket))
        for left in range(0,len(bucket),step):
            panel=bucket[left:left+step];mi={u:i for i,u in enumerate(panel)}
            B=[(hi[h],mi[b],e) for b in panel for h,e in N[b].items() if h in hs]
            def we(a,b,c,d):
                for v in panel[c:d]:
                    for z,f in N[v].items():
                        if z in ss and Srank(z)<Srank(v):
                            for u,e in N[z].items():
                                if u in hs and a<=hi[u]<b:yield hi[u],mi[v],e,f
            fn=contract_stream if use_stream else contract_tile
            parts[4]+=fn(A,B,w,K,K,len(panel),s,we,g)
    return sum(parts),g,parts

def main():
    rng=Random(361231); graphs=checks=edges_checked=0; part_nonzero=[0]*5
    for n in range(1,6):
        universe=list(combinations(range(n),2))
        for bits in range(1<<len(universe)):
            edges=[e for i,e in enumerate(universe) if bits>>i&1];w=[1]*len(edges);expect,gg,cc=brute(n,edges,w);graphs+=1
            for D in range(1,max(2,n)):
                mode=(bits+D)%3;s=1+(bits+D)%2
                val,g,parts=count(n,edges,w,D,s,mode)
                assert (val,g)==(expect,gg),(n,edges,D,s,mode,val,expect,g,gg,parts)
                assert all(x%4==0 and x//4==y for x,y in zip(g,cc))
                checks+=1;edges_checked+=len(g);part_nonzero=[x+bool(y) for x,y in zip(part_nonzero,parts)]
    weighted=0
    for _ in range(750):
        n=rng.randrange(4,12);p=rng.random();edges=[e for e in combinations(range(n),2) if rng.random()<p]
        w=[rng.randrange(-3,4) for e in edges];D=rng.randrange(1,n);expect,gg,_=brute(n,edges,w);graphs+=1
        s=rng.choice((2,3,4))
        for mode in (0,1,2):
            val,g,parts=count(n,edges,w,D,s,mode)
            assert (val,g)==(expect,gg),(n,edges,w,D,s,mode,val,expect,g,gg,parts)
            weighted+=1;edges_checked+=len(g);part_nonzero=[x+bool(y) for x,y in zip(part_nonzero,parts)]
    # Explicit HHLL-rich family: threshold 9, low degree<=3, high nodes
    # each get private leaves to exceed threshold. L-L edges with two high
    # neighbors force multiple nontrivial cycles per edge iteration.
    for _ in range(36):
        H0=range(3); low0=range(3,7); es=set(combinations(H0,2))
        for u,v in [(3,4),(5,6)]:
            es.add((u,v))
            for b in (u,v):
                for h in rng.sample(list(H0),2):es.add((h,b))
        i=7
        for h in H0:
            for k in range(9):es.add((h,i));i+=1
        edges=sorted(es);w=[rng.choice((-3,-2,-1,1,2,3)) for e in edges]
        expect,gg,_=brute(i,edges,w);graphs+=1
        for mode in (0,1):
            val,g,parts=count(i,edges,w,9,2,mode)
            assert (val,g)==(expect,gg),(i,edges,w,val,expect,g,gg,parts)
            weighted+=1;edges_checked+=len(g);part_nonzero=[x+bool(y) for x,y in zip(part_nonzero,parts)]
    # Independent leaf-contraction derivative tests with repeated input handles,
    # non-square padding, multiple terms and independent wedge multiplicities.
    tensor=0
    for _ in range(65):
        R,I,C=[rng.randint(1,10) for _ in range(3)];s=rng.choice((2,3));w=[rng.randrange(-4,5) for _ in range(17)]
        A=[(rng.randrange(R),rng.randrange(I),rng.randrange(len(w))) for _ in range(30)]
        B=[(rng.randrange(I),rng.randrange(C),rng.randrange(len(w))) for _ in range(25)]
        W=[(rng.randrange(R),rng.randrange(C),rng.randrange(len(w)),rng.randrange(len(w))) for _ in range(35)]
        def wedges(a,b,c,d):
            return ((i,j,e,f) for i,j,e,f in W if a<=i<b and c<=j<d)
        val0=0;g0=[0]*len(w)
        for i,j,e,f in W:
            for a,b,x in A:
                if a!=i:continue
                for c,d,y in B:
                    if c!=b or d!=j:continue
                    ids=[e,f,x,y];v=4
                    for h in ids:v*=w[h]
                    val0+=v
                    for idx,h in enumerate(ids):
                        v=4
                        for id2,k in enumerate(ids):
                            if idx!=id2:v*=w[k]
                        g0[h]+=v
        for fn in (contract_tile,contract_stream):
            g=[0]*len(w);val=fn(A,B,w,R,I,C,s,wedges,g)
            assert (val,g)==(val0,g0),(R,I,C,s,val,val0,g,g0)
            tensor+=1
    print('graphs',graphs,'unweighted partition checks',checks,'weighted branch checks',weighted,'edge derivative checks',edges_checked,'nonzero case hits',part_nonzero,'standalone tensor contraction checks',tensor,'all pass')
if __name__=='__main__':main()
