"""Exact finite tests of deterministic Euler-order rounding. Python 3.10+."""
from fractions import Fraction as F
from random import Random
from math import floor, ceil
from itertools import accumulate

def select_shift(b, n):
    # b is already measured in units of delta. Simulate sequence queries by scans.
    P = list(accumulate(b,initial=F(0)))
    H = [i for i,x in enumerate(b) if abs(x) >= F(1,n**3)]
    Q = n**3
    ranges = []
    for i,j in zip([-1]+H,H+[len(b)]):
        if j == i+1: continue
        A = P[i+1:j+1]
        x,y = -max(A),-min(A)
        assert y-x <= F(1,n*n)
        t = floor(x)
        for base in [t,t+1]:
            a=max(0,ceil(Q*(x-base)))
            z=min(Q-1,floor(Q*(y-base)))
            if a<=z: ranges.append((a,z))
    index=0
    for a,z in sorted(ranges):
        if a>index: break
        index=max(index,z+1)
    assert index < Q
    rho=F(index,Q)
    q=[floor(y+rho)-floor(x+rho) for x,y in zip(P,P[1:])]
    assert all(abs(a-b0)<1 for a,b0 in zip(q,b))
    assert all(i in H or not a for i,a in enumerate(q))
    assert sum(q)==0
    return q, index

def main():
    rng=Random(281251)
    count=rotations=wrap=edges=vanish=0
    for _ in range(480):
        n=rng.randrange(5,23)
        parents=[None]+[rng.randrange(i) for i in range(1,n)]
        # Signed flows, with a mixture of exact zeros, tiny values and large values.
        flows=[F(0)]
        for i in range(1,n):
            flows.append(F(rng.randrange(-17,18),rng.choice([3,11,n**3,n**15,n**19])))
        flows[1]=F(4,3)
        b=flows.copy()
        for v in range(1,n):
            b[parents[v]]-=flows[v]
        d=max(map(abs,b))/n**8
        order=[]
        def visit(v):
            order.append(v)
            for w in range(1,n):
                if parents[w]==v: visit(w)
        visit(0)
        for pivot in [0, rng.randrange(n),n-1]:
            a=order[pivot:]+order[:pivot]
            q,idx=select_shift([b[v]/d for v in a],n)
            count+=1
            rotations+=int(pivot!=0)
            wrap+=int(idx!=0)
            vanish+=sum(b[v]!=0 and x==0 for v,x in zip(a,q))
            load=dict(zip(a,q))
            for v in reversed(order[1:]):
                assert load[v] in (floor(flows[v]/d),ceil(flows[v]/d))
                assert load[v]*flows[v]>=0
                load[parents[v]]+=load[v]
                edges+=1
            assert load[0]==0
    assert wrap and vanish
    print('PASS',dict(trees_with_rotations=count,rotated=rotations,nonzero_shifts=wrap,
                      forest_edges=edges,dropped_entries=vanish))
if __name__=='__main__':
    main()

