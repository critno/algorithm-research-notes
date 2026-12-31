#!/usr/bin/env python3
"""Exhaustive check of the connected-domination endpoint/chain identity."""
from itertools import combinations, combinations_with_replacement

def brute(E):
    n=len(E)
    if n==0:return 0
    adj=[{j for j,(a,b) in enumerate(E) if a<=r and l<=b} for l,r in E]
    for k in range(1,n+1):
        for S0 in combinations(range(n),k):
            S=set(S0)
            if set.union(*(adj[i] for i in S))!=set(range(n)):continue
            seen={S0[0]};Q=list(seen)
            while Q:
                u=Q.pop()
                for v in adj[u]&S-seen:seen.add(v);Q.append(v)
            if seen==S:return k
    return None

def greedy(E):
    if not E:return 0
    a=min(r for _,r in E);b=max(l for l,_ in E)
    if a>=b:return 1
    k=0
    while a<b:
        z=max((r for l,r in E if l<=a),default=a)
        if z<=a:return None
        a=z;k+=1
    return k

count=0
for n in range(7):
    for E in combinations_with_replacement([(i,j) for i in range(4) for j in range(i,4)],n):
        assert greedy(E)==brute(E),(E,greedy(E),brute(E));count+=1
print('Connected dominating set brute cases',count,'PASS')
