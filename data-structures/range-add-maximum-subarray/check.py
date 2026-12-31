"""Exact small OMv reduction sanity check; no dynamic asymptotic claim."""
from itertools import product
from random import Random

def maximal(a):
    best=cur=a[0]
    for v in a[1:]:
        cur=max(v,cur+v);best=max(best,cur)
    return best

def trial(M,vectors):
    t=len(M); H=10*(t+1)**2; D=100*(t+1)**3
    A=[];starts=[]
    for j in range(t+1):
        starts.append(len(A));prev=0
        for k in range(1,t+1):
            p=-2*k*k+(M[k-1][j] if j<t else 0)
            A.append(p-prev);prev=p
        A[starts[-1]]+= H if j==t else -H
        if j<t:A.append(-D)
    assert len(A)==t*t+2*t
    h=[-H]*t;oldx=0;queries=0
    for v in vectors:
        for j,z in enumerate(v):
            new=H if z else -H;A[starts[j]]+=new-h[j];h[j]=new
        for i in range(1,t+1):
            x=4*i;delta=x-oldx;A=[a+delta for a in A];oldx=x
            want=H+2*i*i+int(any(M[i-1][j] and v[j] for j in range(t)))
            ans=maximal(A);assert ans==want and max(0,ans)==want
            queries+=1
    return queries

q=matrices=0
for t in range(1,4):
    for bits in product((0,1),repeat=t*t):
        M=[bits[i*t:(i+1)*t] for i in range(t)]
        q+=trial(M,product((0,1),repeat=t));matrices+=1
rng=Random(20261231)
for t in range(4,13):
    for _ in range(40):
        M=[[rng.randrange(2) for _ in range(t)] for _ in range(t)]
        q+=trial(M,([rng.randrange(2) for _ in range(t)] for _ in range(30)));matrices+=1
print('OMv maximum-subarray reduction',matrices,'matrices',q,'whole-array queries including signed resets PASS')
