"""Small exact integer checks for section 8 of note 04.

A consists of 0→1, 2→3, F of all four arcs crossing between the pairs.
ell=4, tau=1/4, U_g=sum positive balances, V_g=2U_g.
A is a cost-zero forest. Each quotient price sets its cheapest F slack to zero.
"""
from itertools import product
from collections import Counter

A=((0,1),(2,3))
F=((0,2),(0,3),(1,2),(1,3))
E=A+F
def div(w):
    b=[0]*4
    for z,(u,v) in zip(w,E):
        b[u]+=z
        b[v]-=z
    return tuple(b)
def grad(v):
    return tuple(v[u]-v[j] for u,j in E)
def dot(x,y):
    return sum(a*b for a,b in zip(x,y))
def boxcorner(r,V):
    return tuple((3 if p>=0 else 5) if i<2 else (0 if p>=0 else V) for i,p in enumerate(r))
def norm(t):
    return 4*sum(map(abs,t[:2]))

def test():
    seen=Counter()
    for mass in (1,2,3):
        bins=[g for g in product(range(mass+1),repeat=4) if sum(g)==mass]
        # Group every integral feasible flow by right-hand side.
        by_b={}
        for g in bins:
            for z in product(range(6), repeat=2):
                w=z+g
                b=div(w)
                if 3<=min(z) and max(z)<=5: by_b.setdefault(b,[]).append(w)
        for b,ww in by_b.items():
            U=sum(max(t,0) for t in b)
            V=2*U
            raw=[]
            for g in bins:
                z=(b[0]-g[0]-g[1], -b[3]-g[1]-g[3])
                if min(z)>=0:
                    assert div(z+g)==b
                    raw.append(z+g)
            for costs in product((0,8,16), repeat=4):
                if min(costs)!=0: continue
                c=(0,0)+costs
                vals=[dot(c,w) for w in raw]
                best=min(vals)
                boxbest=min(dot(c,w) for w in ww)
                opts=[w for w,v in zip(raw,vals) if v==best]
                seen['instances']+=1
                R=min(max(p for p,g in zip(costs,w[2:]) if g) for w in ww)
                if R==0:
                    assert best==boxbest==0
                    seen['zero']+=1
                    continue
                hi=[p>=R for p in costs]
                # Every predecessor-violating cut should work.
                N=0
                for v in product((0,1),repeat=4):
                    dv=grad(v)
                    h=sum(max(3*t,5*t) for t in dv[:2])+sum(max(0,t*V) for t,x in zip(dv[2:],hi) if not x)
                    if dot(b,v)<=h: continue
                    N+=1
                    gnorm=norm(dv)
                    assert gnorm>0 and R%gnorm==0
                    t=R//gnorm
                    def project(t):
                        q=[t*y for y in v]
                        p=[z-t*l for z,l in zip(c,dv)]
                        shift=min(p[2:])
                        q[0]+=shift
                        q[1]+=shift
                        p=[x-y for x,y in zip(c,grad(q))]
                        return dot(q,b)+dot(p,boxcorner(p,V)),p
                    D0,_=project(0)
                    D,p=project(t)
                    assert D0==0 and D>=t*(dot(b,v)-h)>0 and D<=boxbest and norm(p)==R
                    for x in opts:
                        assert dot((x[0]-4,x[1]-4),p[:2])<= -R//4+boxbest-D
                        seen['derivative']+=1
                    seen['cut']+=1
                assert N>0
    print(dict(seen))
if __name__=='__main__': test()
