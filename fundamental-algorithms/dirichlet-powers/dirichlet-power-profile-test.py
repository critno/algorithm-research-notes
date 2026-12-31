"""Checks weighted profile enumeration and coefficient sums against independent
ordinary modular powers. No arithmetic-network engine implementation.
"""
import importlib.util,random
from itertools import product
from collections import Counter
from pathlib import Path
spec=importlib.util.spec_from_file_location('original',Path(__file__).with_name('dirichlet-power-test.py'))
o=importlib.util.module_from_spec(spec);spec.loader.exec_module(o)

def profiles(levels,b,p):
    def go(i,left):
        if i==len(levels):
            yield tuple(hs);return
        w=p**levels[i]
        for h in range(left//w+1):
            hs.append(h)
            yield from go(i+1,left-h*w)
            hs.pop()
    hs=[]
    return go(0,b)

def profile_counts(N,f,levels,hs,p):
    # Count actual choices with precisely the specified floor log2 profile,
    # directly multiply the weighted factors and discard products >N.
    # f(1)=1, so omit unit slots.
    h=[0]*(N+1);h[1]=1
    for l,s in zip(levels,hs):
        if s==0:continue
        e=p**l
        nxt=[0]*(N+1)
        for a in range(1<<s,min(N+1,1<<(s+1))):
            ae=a**e
            if ae>N:break
            for x in range(1,N//ae+1):
                if h[x]:nxt[x*ae]+=h[x]*f[a]
        h=nxt
        if not any(h):break
    return h

def charge(levels,hs,p,b):
    # Unit leaf width is zero (omitted); others use w=h+2
    # A node's weight is sum descendants, and powering prefix weights
    # are tracked exactly. No gadget constants beyond simple object counts.
    J=max(levels,default=0)
    Ws=[[] for _ in range(J+1)]
    for l,h in zip(levels,hs):
        if h:Ws[l].append(h+2)
    S=0;T=0
    for l,ws in enumerate(Ws):
        S+=3*sum(ws);T+=3*len(ws) # leaf variable and two comparisons
        while len(ws)>1:
            nw=[]
            for i in range(0,len(ws),2):
                if i+1==len(ws):nw.append(ws[i]);continue
                w=ws[i]+ws[i+1];S+=4*w;T+=4;nw.append(w) # var+chain+2 products
            ws=nw
        Ws[l]=ws
    v=0
    for l in range(J,-1,-1):
        z=Ws[l][0] if Ws[l] else 0
        if v:
            d=1
            for bit in bin(p)[3:]:
                d*=2;S+=4*d*v;T+=4
                if bit=='1':
                    d+=1;S+=4*d*v;T+=4
            assert d==p
        if z and v:S+=4*(z+p*v);T+=4
        v=z+p*v
    S+=5*max(b*3,v,1);T+=5 # full root copy+comparison
    assert v<=3*b
    return S,T

def main():
    rr=random.Random(20261231)
    checks=0;profile_count=0;coeff_count=0;max_S_ratio=0;max_objects=0
    for N in [2,3,4,7,8,15,16]:
        b=N.bit_length()
        for p,a in [(2,1),(2,2),(2,3),(3,1),(3,2),(5,1)]:
            m=p**a
            for k in [0,1,2,3,m-1,m,m+1,-1,rr.getrandbits(128),-rr.getrandbits(128)]:
                c,r=o.digit_plan(N,k,p,a)
                levels=[l for l,cl in enumerate(c) for j in range(cl)]
                for f in ([0]+[1]*N,[0]+[sum(n%d==0 for d in range(1,n+1)) for n in range(1,N+1)]):
                    got=[0]*(N+1)
                    for hs in profiles(levels,b,p):
                        S,T=charge(levels,hs,p,b);max_objects=max(max_objects,T)
                        max_S_ratio=max(max_S_ratio,S/(b*(1+m.bit_length())))
                        q=profile_counts(N,f,levels,hs,p)
                        for n in range(1,N+1):got[n]=(got[n]+q[n])%m
                        profile_count+=1
                    assert got==o.power(f,k,m),(N,p,a,k,got,o.power(f,k,m))
                    checks+=1;coeff_count+=N
    print('cases',checks,'profiles',profile_count,'coefficient checks',coeff_count)
    print('max simple-object width budget ratio (per profile) ',max_S_ratio,'max objects',max_objects)
    print('All direct coefficient checks passed.')
if __name__=='__main__':main()
