"""Exact tests for cluster aggregation, lazy spine state, and graph-level interpretation."""
from dataclasses import dataclass
from collections import defaultdict
from itertools import combinations
from random import Random

@dataclass(frozen=True)
class Summary:
    boundary: tuple
    internal: tuple # count, max, sum squares, leaves, isolates
    closed: int
    weight: int
    D: int
    S: tuple
    dist: tuple

def edge(u,v):return tuple(sorted((u,v)))

def path(E,u,v):
    a=defaultdict(list)
    for x,y in E:a[x].append(y);a[y].append(x)
    todo=[u];pred={u:None}
    for x in todo:
        for y in a[x]:
            if y not in pred:pred[y]=x;todo.append(y)
    assert v in pred
    p=[]
    while pred[v] is not None:
        u=pred[v];p.append(edge(u,v));v=u
    return frozenset(p)

def summary(E,V,B,closed,w):
    a=defaultdict(list);deg=defaultdict(int)
    for u,v in E:
        if edge(u,v) not in closed:a[u].append(v);a[v].append(u)
        else:deg[u]+=1;deg[v]+=1
    seen=set(); boundary=[]; internal=[]
    for z in V:
        if z in seen:continue
        Q=[z];seen.add(z)
        for u in Q:
            for v in a[u]:
                if v not in seen:seen.add(v);Q.append(v)
        X=tuple(sorted(set(Q)&B)); W=sum(w[u] for u in Q); d=sum(deg[u] for u in Q)
        if X:boundary.append((X,W,d))
        else:internal.append((W,d))
    I=(len(internal),max([0]+[W for W,d in internal]),sum(W*W for W,d in internal),sum(d==1 for W,d in internal),sum(d==0 for W,d in internal))
    D=0;S={z:0 for z in B};dist={}
    for u,v in combinations(sorted(V),2):
        k=len(path(E,u,v)&closed);D+=w[u]*w[v]*k
        if u in B:S[u]+=w[v]*k
        if v in B:S[v]+=w[u]*k
        if u in B and v in B:dist[u,v]=k
    return Summary(tuple(sorted(boundary)),I,len(closed),sum(w[z] for z in V),D,tuple(sorted(S.items())),tuple(sorted(dist.items())))

def merge(A,B,bd,x,w):
    a=[v for v in A.boundary if x in v[0]];b=[v for v in B.boundary if x in v[0]]
    assert len(a)==len(b)==1
    a=a[0];b=b[0]
    records=[v for v in A.boundary if v!=a]+[v for v in B.boundary if v!=b]+[(tuple(sorted(set(a[0])|set(b[0]))),a[1]+b[1]-w[x],a[2]+b[2])]
    I=[A.internal[i]+B.internal[i] for i in range(5)];I[1]=max(A.internal[1],B.internal[1])
    out=[]
    for t,W,d in records:
        t=tuple(z for z in t if z in bd)
        if t:out.append((t,W,d))
        else:
            I[0]+=1;I[1]=max(I[1],W);I[2]+=W*W;I[3]+=int(d==1);I[4]+=int(d==0)
    Sa=dict(A.S);Sb=dict(B.S);da=dict(A.dist);db=dict(B.dist)
    def dd(dic,u,v):return 0 if u==v else dic[edge(u,v)]
    D=A.D+B.D+(B.weight-w[x])*Sa[x]+(A.weight-w[x])*Sb[x]
    S={}
    for z in bd:
        if z in Sa:S[z]=Sa[z]+(B.weight-w[x])*dd(da,z,x)+Sb[x]
        else:S[z]=Sb[z]+(A.weight-w[x])*dd(db,z,x)+Sa[x]
    ds={}
    for s,t in combinations(sorted(bd),2):
        if s in Sa and t in Sa:ds[s,t]=dd(da,s,t)
        elif s in Sb and t in Sb:ds[s,t]=dd(db,s,t)
        elif s in Sa:ds[s,t]=dd(da,s,x)+dd(db,x,t)
        else:ds[s,t]=dd(db,s,x)+dd(da,x,t)
    return Summary(tuple(sorted(out)),tuple(I),A.closed+B.closed,A.weight+B.weight-w[x],D,tuple(sorted(S.items())),tuple(sorted(ds.items())))

class Node:
    def __init__(self,E,V,B,w,A=None,Z=None,mass=None):
        self.E=frozenset(E);self.V=set(V);self.B=set(B);self.w=w;self.A=A;self.Z=Z;self.lazy=0
        self.P=path(E,*sorted(B)) if len(B)==2 else frozenset()
        if A is None:
            self.mass=dict(mass)
            self.mu=min((mass[e] for e in self.P),default=None)
            self.mult=sum(mass[e]==self.mu for e in self.P)
            off={e for e in self.E-self.P if mass[e]==0}
            self.on=summary(E,V,B,off,w)
            self.mn=summary(E,V,B,off|{e for e in self.P if mass[e]==self.mu},w)
        else:self.pull()

    def actual(self):return self.mn if self.mu==0 else self.on
    def pull(self):
        A,Z=self.A,self.Z
        x,=A.V&Z.V
        ia=bool(A.P&self.P);iz=bool(Z.P&self.P)
        assert not ia or A.P<=self.P
        assert not iz or Z.P<=self.P
        assert (A.P if ia else frozenset())|(Z.P if iz else frozenset())==self.P
        m=[C.mu for C,yes in [(A,ia),(Z,iz)] if yes]
        self.mu=min(m) if m else None
        self.mult=sum(C.mult for C,i in [(A,ia),(Z,iz)] if i and C.mu==self.mu)
        self.on=merge(A.on if ia else A.actual(),Z.on if iz else Z.actual(),self.B,x,self.w)
        self.mn=merge((A.mn if A.mu==self.mu else A.on) if ia else A.actual(),(Z.mn if Z.mu==self.mu else Z.on) if iz else Z.actual(),self.B,x,self.w)
    def add(self,d):
        if not self.P:return
        assert self.mu+d>=0
        self.mu+=d;self.lazy+=d
    def push(self):
        if self.A is None:
            for e in self.P:self.mass[e]+=self.lazy
        else:
            for C in (self.A,self.Z):
                if C.P&self.P:C.add(self.lazy)
        self.lazy=0
    def check(self,mass):
        off={e for e in self.E-self.P if mass[e]==0}
        mu=min((mass[e] for e in self.P),default=None)
        assert self.mu==mu and self.mult==sum(mass[e]==mu for e in self.P)
        assert self.on==summary(self.E,self.V,self.B,off,self.w)
        assert self.mn==summary(self.E,self.V,self.B,off|{e for e in self.P if mass[e]==mu},self.w)
        assert self.actual()==summary(self.E,self.V,self.B,{e for e in self.E if mass[e]==0},self.w)
        self.push()
        if self.A is not None:
            self.A.check(mass);self.Z.check(mass);self.pull()
        else:assert self.mass=={e:mass[e] for e in self.E}

def cluster(E,V,B,mass,w,rng):
    full={u:{e for e in E if u in e} for u in V}
    def borders(edges,vs):return {u for u in vs if (u in B) or full[u]-edges}
    nodes=[Node([e],e,borders({e},e),w,mass={e:mass[e]}) for e in E]
    assert all(len(N.B)<=2 for N in nodes)
    while len(nodes)>1:
        choices=[]
        for i,j in combinations(range(len(nodes)),2):
            a,z=nodes[i],nodes[j]
            if len(a.V&z.V)!=1:continue
            ee=a.E|z.E;vv=a.V|z.V;bb=borders(ee,vv)
            if len(bb)<=2:choices.append((i,j,ee,vv,bb))
        assert choices
        i,j,ee,vv,bb=rng.choice(choices)
        a,z=nodes[i],nodes[j]
        nodes=[N for k,N in enumerate(nodes) if k not in (i,j)]+[Node(ee,vv,bb,w,a,z)]
    if not nodes:
        return Node([],V,B,w,mass={})
    return nodes[0]

def finalized(s):
    I=list(s.internal)
    for _,W,d in s.boundary:
        I[0]+=1;I[1]=max(I[1],W);I[2]+=W*W;I[3]+=int(d==1);I[4]+=int(d==0)
    return tuple(I)+(s.closed,s.D)

def comps(V,E):
    a=defaultdict(list)
    for u,v in E:a[u].append(v);a[v].append(u)
    seen=set();out=[]
    for x in V:
        if x in seen:continue
        Q=[x];seen.add(x)
        for z in Q:
            for h in a[z]:
                if h not in seen:seen.add(h);Q.append(h)
        out.append(set(Q))
    return out

def test_graph(n,E,rng):
    V=set(range(n)); T=[];p=list(range(n))
    def find(x):
        while p[x]!=x:x=p[x]
        return x
    ee=list(E);rng.shuffle(ee)
    for u,v in ee:
        a,b=find(u),find(v)
        if a==b:continue
        p[b]=a;T.append(edge(u,v))
    F=set(T);mass=dict.fromkeys(F,0)
    for u,v in E-F:
        for h in path(F,u,v):mass[h]+=1
    compsG=comps(V,E);k=len(compsG)
    bridges={e for e in E if len(comps(V,E-{e}))>k}
    assert bridges=={e for e in F if mass[e]==0}
    ans=[0]*7
    w=dict.fromkeys(V,1)
    for C in compsG:
        Fc={e for e in F if e[0] in C}
        r=cluster(Fc,C,set(),mass,w,rng);r.check(mass)
        s=finalized(r.actual())
        for j in range(7):
            if j==1:ans[j]=max(ans[j],s[j])
            else:ans[j]+=s[j]
    B=comps(V,E-bridges);sizes=list(map(len,B));deg=[sum((a in X)^(b in X) for a,b in bridges) for X in B]
    D=0
    for C in compsG:
        for e in bridges:
            u,v=e
            if u not in C:continue
            X=next(c for c in comps(C,{a for a in E-{e} if a[0] in C}) if u in c)
            D+=len(X)*(len(C)-len(X))
    assert ans==[len(B),max(sizes),sum(x*x for x in sizes),sum(d==1 for d in deg),sum(d==0 for d in deg),len(bridges),D],(E,ans,B,deg,D)
    return len(bridges)

def main():
    rng=Random(261231);updates=0;forestchecks=0;totalbridges=0;gchecks=0
    for i in range(1200):
        n=rng.randint(2,15);V=set(range(n));E={edge(u,rng.randrange(u)) for u in range(1,n)};w={u:rng.randrange(6) for u in V}
        mass={e:rng.randrange(5) for e in E}
        for t in range(3):
            B=set(rng.sample(sorted(V),rng.randrange(3)))
            r=cluster(E,V,B,mass,w,rng);r.check(mass);forestchecks+=1
            if len(B)==2:
                for _ in range(3):
                    d=rng.randrange(-r.mu,4)
                    r.add(d)
                    for e in r.P:mass[e]+=d
                    r.check(mass);updates+=1
    for n in range(1,6):
        E=list(combinations(range(n),2))
        for mask in range(1<<len(E)):
            totalbridges+=test_graph(n,{e for i,e in enumerate(E) if mask>>i&1},rng);gchecks+=1
    for _ in range(1000):
        n=rng.randint(2,13);E={e for e in combinations(range(n),2) if rng.random()<rng.random()}
        totalbridges+=test_graph(n,E,rng);gchecks+=1
    print("Checked random top-tree root decompositions:",forestchecks)
    print("Checked weighted lazy spine updates:",updates)
    print("Checked exhaustive/random general graphs:",gchecks,"actual bridge observations:",totalbridges)
    print("PASS: both states, joins/splits, path increments, all physical-root aggregates")
if __name__=="__main__":main()
