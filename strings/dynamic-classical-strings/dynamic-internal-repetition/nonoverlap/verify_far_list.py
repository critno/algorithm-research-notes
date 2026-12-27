import random
rng=random.Random(271227)
def witness(A,T,K,typed,l,r):
    def ok(a,b):return b[0]-a[0]>=T and (not typed or a[1]!=b[1])
    idx=[i for i,a in enumerate(A) if l<=a[0]<=r]
    brute=any(ok(A[i],A[j]) for i in idx for j in idx if i<j)
    sparse=any(ok(A[i],A[j]) for i in idx for j in idx if i<j and j-i<=K)
    assert brute==sparse,(A,T,K,typed,l,r)
for _ in range(50000):
    n=rng.randrange(1,55)
    A=sorted((rng.randrange(200),rng.randrange(2),i) for i in range(n))
    T=rng.randrange(1,50)
    D=max(sum(x[0]<=a[0]<x[0]+T for a in A) for x in A)
    l=rng.randrange(201);r=rng.randrange(l,201)
    for typed in [False,True]:witness(A,T,2*D+1,typed,l,r)
print("far-list range witness checks:",100000)
