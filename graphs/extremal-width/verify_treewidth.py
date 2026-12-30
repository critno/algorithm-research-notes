#!/usr/bin/env python3
"""Exact-rational three-group treewidth certificate (standard library only)."""
from fractions import Fraction as Q
from functools import lru_cache
def unit_log(x):
    assert 1 <= x <= 2
    t=(x-1)/(x+1); p=t; ss=Q(0)
    for j in range(24):
        ss+=2*p/(2*j+1); p*=t*t
    return ss, ss+2*p/(49*(1-t*t))
L2=unit_log(Q(2))
@lru_cache(None)
def log(x):
    assert x>0
    i=0
    while x<1: x*=2; i-=1
    while x>2: x/=2; i+=1
    l,h=unit_log(x)
    return (l+i*L2[0],h+i*L2[1]) if i>=0 else (l+i*L2[1],h+i*L2[0])
D=7; S=Q(631,2000); C=(1-S)/2
rows=[[0,1,317291,468037691,468107370,263028309],[1,2,949962,467938577,468147642,262925141],[2,4,1894249,467789398,468207613,262771531],[4,8,3766174,467489242,468326010,262468335],[8,16,7445960,466881985,468556873,261877402],[16,32,14567549,465641451,468996623,260752768],[32,64,27980392,463067955,469799818,258701955],[64,128,52188020,457617954,471167704,255219095],[128,256,93446728,445812927,473260558,249914011],[256,512,159438751,419628933,475986176,243047312],[512,1024,258962761,359073297,478544814,236644212]]
assert C/3 > Q(D-1,(D-2)**2)*S
last=0; best=None
for l,r,*Z in rows:
    assert l==last and l<r<=1024
    last=r
    y=list(map(Q,Z))
    z=sum(u*u for u in y[:3])+2*y[3]*sum(y[:3])+y[3]**2
    for t in (l,r):
        a=C*t/(2*1024); q=[a,C-a,C,S]
        upper=(D-1)*sum(p*log(p)[1] for p in q if p)-D*sum(p*log(u)[0] for p,u in zip(q,y) if p)+Q(D,2)*log(z)[1]
        assert upper < -Q(1,2000)
        best=upper if best is None else max(best,upper)
assert last==1024
print("All exact rational inequalities passed; max certified upper bound",float(best))
print("Treewidth coefficient", 2*S/D,float(2*S/D))
