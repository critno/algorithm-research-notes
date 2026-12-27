"""Explicit time intersections. Reference model without balanced updates."""
from test_episode import rows
class Dyadic:
    def __init__(self,n,states):
        self.n,self.states,self.layers = n,states,{}
        self.build(0,len(states))

    def build(self,a,b):
        if b-a == 1: edges = self.states[a]
        else:
            m = (a+b)//2
            edges = self.build(a,m) & self.build(m,b)
        self.layers[a,b] = (edges,rows(self.n,[edges],set())[0])
        return edges

    def common(self,x,l,r):
        def rec(a,b):
            if l<=a and b<=r+1: return self.layers[a,b][0]
            m = (a+b)//2
            if r<m: return rec(a,m)
            if l>=m: return rec(m,b)
            return rec(a,m) & rec(m,b)
        return rows(self.n,[rec(0,len(self.states))],set())[0][x]

def cut_schedule(grid,c):
    splits = {}
    for p in grid.pieces[c].values():
        for x,y in zip(p.fragments,p.fragments[1:]):
            splits.setdefault(p.start,set()).add((x[-1],y[0]))
    states = []
    for t,edges in enumerate(grid.schedule(c)[:grid.tmax+1]):
        assert splits.get(t,set())<=edges
        states.extend([edges, edges-splits.get(t,set()), edges])
    return states
