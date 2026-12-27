import random,itertools
rng=random.Random(261227)
# A run is start,length,phase; same necklace/p as already assumed.
def check_oriented(A,B,P,L):
    s,R,a=A;t,S,b=B
    if min(R,S)<L:return None
    c=(b+S-L)%P
    for ql,qh,qd in [(0,a-1,P-a),(a,P-1,-a)]:
        for rl,rh,rd in [(0,c,c),(c+1,P-1,c+P)]:
            lo=max(ql,rl,rd-(S-L)); hi=min(qh,rh,(R-L)-qd)
            if lo<=hi and qd+rd<=t+S-s-2*L:
                x=lo
                i=s+(x-a)%P;j=t+S-L-(c-x)%P
                assert s<=i<=s+R-L and t<=j<=t+S-L
                assert j-i>=L and (a+i-s)%P==(b+j-t)%P
                return i,j
    return None
def brute(A,B,P,L):
    s,R,a=A;t,S,b=B
    if min(R,S)<L:return False
    # enumerate phases independently; use explicit earliest/latest start scans
    li={};rj={}
    for i in range(s,s+R-L+1):li.setdefault((a+i-s)%P,i)
    for j in range(t,t+S-L+1):rj[(b+j-t)%P]=j
    return any(x in rj and rj[x]-i>=L for x,i in li.items())
checks=0
for P in range(1,6):
    for a,b in itertools.product(range(P),repeat=2):
        for R,S in itertools.product(range(1,12),repeat=2):
            for t in [-7,-1,0,3,10]:
                for L in [1,2,4,8,11]:
                    A=(0,R,a);B=(t,S,b)
                    assert bool(check_oriented(A,B,P,L))==brute(A,B,P,L),(A,B,P,L)
                    checks+=1
for _ in range(20000):
    P=rng.randrange(1,40);ell=rng.randrange(9*P,12*P);L=rng.randrange(ell,2*ell)
    A=(0,rng.randrange(ell,30*ell),rng.randrange(P))
    B=(rng.randrange(-4*ell+1,4*ell),rng.randrange(ell,30*ell),rng.randrange(P))
    cA=(A[0],min(A[1],10*ell),A[2]);cB=(B[0],min(B[1],10*ell),B[2])
    for X,Y,x,y in [(A,B,cA,cB),(B,A,cB,cA)]:
        assert bool(check_oriented(X,Y,P,L))==bool(check_oriented(x,y,P,L))
        if rng.randrange(20)==0:assert bool(check_oriented(X,Y,P,L))==brute(X,Y,P,L)
        checks+=1
print("C phase/orientation/cap checks:",checks)
# Top D+1 lemma with duplicated coordinates and negative weights.
for _ in range(20000):
    A=[(rng.randrange(30),rng.randrange(-20,20),i) for i in range(rng.randrange(1,20))]
    B=[(rng.randrange(30),rng.randrange(-20,20),i) for i in range(rng.randrange(1,20))]
    T=rng.randrange(1,20)
    D=max([sum(abs(a[0]-b[0])<T for b in B) for a in A]+[sum(abs(a[0]-b[0])<T for a in A) for b in B])
    top=lambda C:sorted(C,key=lambda t:(t[1],t[2]),reverse=True)[:D+1]
    best=lambda C,E:max((a[1]+b[1] for a in C for b in E if abs(a[0]-b[0])>=T),default=-999)
    assert best(A,B)==best(top(A),top(B))
print("top-candidate random groups: 20000")
# Simulate physical insertions/deletions, verify every surviving changed near
# pair is contained in old/new local windows.
for _ in range(10000):
    N=rng.randrange(2,100); pos=rng.sample(range(N),rng.randrange(1,N+1))
    T=rng.randrange(1,N+1);d=rng.randrange(N)
    ins=rng.randrange(2)
    survive=[p for p in pos if ins or p!=d]
    new={p:p+(1 if ins else -1) if p>=d else p for p in survive}
    for a,b in itertools.combinations(survive,2):
        old=abs(a-b);n=abs(new[a]-new[b])
        if old!=n and min(old,n)<T:
            assert abs(a-d)<=T+2 and abs(b-d)<=T+2
print("distance-window edit checks: 10000")
