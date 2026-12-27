"""Check E07 forest ranks and clean cut counts. Needs NetworkX."""
from random import Random
from collections import Counter
import networkx as nx


def trial(rng,total):
    n = rng.randint(1,21)
    V = range(n)
    y = [rng.randint(-10**6,10**6) for _ in V]
    E = []
    for _ in range(rng.randint(1,4*n)):
        a,b = rng.randrange(n),rng.randrange(n)
        err = rng.choice([0,0,0,rng.randrange(-4,5),rng.randrange(-10**9,10**9)])
        E.append((a,b,y[a]-y[b]+err))
    G = nx.MultiDiGraph()
    G.add_nodes_from(V)
    arcs = [(i,j,s*c) for a,b,c in E for i,j,s in ((a,b,1),(b,a,-1))]
    for k,(i,j,c) in enumerate(arcs):
        G.add_edge(i,j,k,capacity=1,weight=c)
    opt,x = nx.network_simplex(G)
    R = nx.MultiDiGraph()
    R.add_nodes_from(V)
    for k,(i,j,c) in enumerate(arcs):
        f=x[i][j][k]
        R.add_edge(j if f else i,i if f else j,k,weight=(-c if f else c))
    q,trees = {},[]
    for C in nx.weakly_connected_components(R):
        r = min(C)
        d = nx.single_source_bellman_ford_path_length(R,r)
        assert set(C)==set(d)
        q.update({i:-v for i,v in d.items()})
        T = nx.Graph()
        T.add_nodes_from(C)
        for i,j,k,a in R.edges(C,data=True,keys=True):
            if d[i]+a['weight']==d[j]:
                T.add_edge(i,j,k=k//2)
        assert nx.is_connected(T)
        trees.append(nx.minimum_spanning_tree(T))
    assert sum(abs(c-q[i]+q[j]) for i,j,c in E)==-opt
    for cmp in [y,[0]*n,[rng.randrange(-10**6,10**6) for _ in V]]:
        z = [cmp[i]-q[i] for i in V]
        errs = [abs(c-cmp[i]+cmp[j]) for i,j,c in E]
        for k,tau in enumerate(sorted(errs,reverse=True)+[0]):
            total["ranks"] += 1
            bad = {t for t,x in enumerate(errs) if x>tau}
            assert len(bad)<=k
            covered = set(bad)
            for T in trees:
                F = T.copy()
                F.remove_edges_from([(i,j) for i,j,a in F.edges(data=True) if a['k'] in bad])
                parts = sorted(nx.connected_components(F),key=lambda P:z[min(P)])
                left = set()
                for a,b in zip(parts,parts[1:]):
                    left.update(a)
                    if z[min(b)]-z[min(a)]<=3*n*tau:
                        continue
                    total["gaps"] += 1
                    clean = {t for t,(i,j,c) in enumerate(E)
                             if t not in bad and ((i in left)!=(j in left))}
                    assert len(clean)<=k
                    covered.update(clean)
            assert len(covered)<=k*k+k
            assert all(t in covered or abs(c-q[i]+q[j])<=6*n*n*tau
                       for t,(i,j,c) in enumerate(E))


if __name__ == '__main__':
    rng = Random(275007)
    counts = Counter()
    for _ in range(300):
        trial(rng,counts)
    print("300 tests",dict(counts))
