from itertools import combinations
from functools import lru_cache

N, K = 11, 5
edges = [(0,5),(0,6),(1,7),(2,7),(2,10),(3,5),(3,8),(3,9),(4,8),(5,8),(5,6),(5,9),(6,7),(6,9),(7,10),(9,10)]
adj = [[0]*N for _ in range(N)]
for u,v in edges:
    adj[u][v] = adj[v][u] = 2 if (u,v)==(0,6) else 1
@lru_cache(None)
def count(mask):
    if not mask: return 1
    i = (mask & -mask).bit_length()-1
    rest = mask ^ (1<<i)
    return sum(adj[i][j]*count(rest^(1<<j)) for j in range(N) if rest>>j&1 and adj[i][j])
Z = [count(s|(((1<<N)-1)^((1<<K)-1))) for s in range(1<<K)]
assert Z == [2,0,0,2,0,2,1,0,0,6,1,0,3,0,0,5,0,4,1,0,2,0,0,3,3,0,0,2,0,3,2,0]
def det(A):
    if not A: return 1
    return sum((-1)**i*a*det([row[:i]+row[i+1:] for row in A[1:]]) for i,a in enumerate(A[0]))
tested=0
for t,z in enumerate(Z):
    if not z: continue
    for r in range(K):
        for d in [-1,1]:
            perm=[(r+d*i)%K for i in range(K)]
            A=[[0]*K for _ in range(K)]
            for i,j in combinations(range(K),2):
                A[i][j]=(-1)**(i+j-1)*Z[t^(1<<perm[i])^(1<<perm[j])]
                A[j][i]=-A[i][j]
            mins=[]
            for j in range(1,K):
                for k in range(j,K):
                    rows=[x-1 for x in range(1,K-k)]+[x-1 for x in range(K-k+j,K+1)]
                    cols=range(K-j)
                    mins.append((-1)**(j*k)*det([[A[i][x] for x in cols] for i in rows]))
            assert min(mins)<0,(t,r,d,mins)
            tested+=1
print("Actual planar signature, all",tested,"twisted/rotated/reflected charts have a negative required minor.")

def pf_values(A):
    n=len(A)
    f=[0]*(1<<n); f[0]=1
    for s in range(1,1<<n):
        i=(s&-s).bit_length()-1; rem=s^(1<<i); sign=1
        for j in range(i+1,n):
            if rem>>j&1:
                f[s]+=sign*A[i][j]*f[rem^(1<<j)]
                sign=-sign
    return f
def pairings(s):
    if s==0:
        yield []
        return
    a=s&-s; rest=s^a
    for j in range(rest.bit_length()):
        b=1<<j
        if rest&b:
            for tail in pairings(rest^b): yield [a|b]+tail
def noncrossing(p):
    chords=[tuple(i for i in range(x.bit_length()) if x>>i&1) for x in p]
    return not any(a<c<b<d for a,b in chords for c,d in chords)
def nc_exchange(f,s,t):
    for p in pairings(s^t):
        if not noncrossing(p): continue
        Q=[s]
        for x in p: Q += [y^x for y in Q]
        if all(f[x]>0 for x in Q): return True
    return False
def has_peel(f,n):
    states=[s for s,x in enumerate(f) if x>0]
    active=[i for i in range(n) if any((s^states[0])>>i&1 for s in states)]
    for i,j in zip(active,active[1:]+active[:1]):
        p=(1<<i)|(1<<j)
        for x in [0,1<<i,1<<j,p]:
            src=[s for s in states if s&p==x]
            if src and all(f[s^p]>0 for s in src): return True
    return False
E=[(0,1),(0,3),(0,4),(0,5),(1,2),(1,3),(1,5),(2,3),(2,4),(3,4),(4,5)]
A=[[int((i,j) in E) for j in range(6)] for i in range(6)]
f=pf_values(A)
assert min(f)>=0 and not has_peel(f,6)
assert not nc_exchange(f,3,60)
print("First chart nonnegative but no adjacent peel, violates necessary noncrossing exchange.")
A=[[0,9,13,6,3,0],[0,0,12,3,9,6],[0,0,0,0,9,12],[0,0,0,0,9,8],[0,0,0,0,0,6],[0,0,0,0,0,0]]
f=pf_values(A)
assert min(f)>=0 and not has_peel(f,6)
states=[s for s,x in enumerate(f) if x>0]
assert all(nc_exchange(f,s,t) for s in states for t in states)
print("Second chart nonnegative, no adjacent peel, yet passes all noncrossing support exchanges.")
