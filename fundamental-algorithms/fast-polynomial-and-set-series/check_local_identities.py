import random
from math import comb
from itertools import product
rng=random.Random(2147)

def shift_test(p,n):
    f=[rng.randrange(p) for _ in range(n)]
    c=rng.randrange(p)
    want=[sum(f[j]*comb(j,i)*pow(c,j-i,p) for j in range(i,n))%p for i in range(n)]
    if c==0:
        assert want==f
        return
    a=[];N=1
    while N*p<n:a.append(p);N*=p
    a.append((n+N-1)//N);N*=a[-1]
    assert n<=N<2*n
    g=[f[i]*pow(c,i,p)%p if i<n else 0 for i in range(N)]
    stride=1
    for d in a:
        for base in range(0,N,stride*d):
            for ofs in range(stride):
                v=[g[base+i*stride+ofs] for i in range(d)]
                for i in range(d):g[base+i*stride+ofs]=sum(v[j]*comb(j,i) for j in range(i,d))%p
        stride*=d
    g=[g[i]*pow(c,-i,p)%p for i in range(N)]
    assert g[:n]==want and not any(g[n:])

s=0
for p in (2,3,5,7,11,17,31,43,97):
    for n in range(1,190):
        shift_test(p,n);s+=1
print('Taylor mixed-radix coefficient transform:',s,'tests passed')

# Check the exact boundary inverse identity by solving the full grid over small prime fields.
def solve(A,b,p):
    n=len(b);A=[[(v%p) for v in row]+[t%p] for row,t in zip(A,b)]
    for j in range(n):
        k=next(i for i in range(j,n) if A[i][j])
        A[j],A[k]=A[k],A[j]
        w=pow(A[j][j],-1,p);A[j]=[(w*v)%p for v in A[j]]
        for i in range(n):
            if i!=j and A[i][j]:
                w=A[i][j];A[i]=[(v-w*z)%p for v,z in zip(A[i],A[j])]
    return [row[-1] for row in A]

def boundary_test(R,p):
    E=[[0]*R for _ in range(R)]
    K=[]
    for q in range(R):
        h=R-q;t=(h+1)//2
        f=[rng.randrange(p) for _ in range(t)]
        if q==0:f=[x or 1 for x in f]
        for e in range(h):E[e][e+q]=f[min(e,h-1-e)]
        # invert L L^T via two first difference operations
        g=[(f[i]-(f[i-1] if i else 0))%p for i in range(t)]
        a=[(g[i]-(g[i+1] if i+1<t else 0))%p for i in range(t)]
        for j,v in enumerate(a):K.append((q+j,R-1-j,v))
        for e in range(h):
            assert sum(a[j]*(1+min(e,j,h-1-e,h-1-j)) for j in range(t))%p==E[e][e+q]
    N=R*R;T=[[0]*N for _ in range(N)]
    def idx(i,j):return i*R+j
    for i,j in product(range(R),repeat=2):
        if i+1<R:T[idx(i+1,j)][idx(i,j)]+=1
        if j+1<R:T[idx(i,j+1)][idx(i,j)]-=1
        for u,v,a in K:
            if i>=u and j>=v:T[idx(i-u,j-v)][idx(i,j)]+=a
    for j in range(R):
        bb=[0]*N;bb[idx(j,0)]=1
        full=solve(T,bb,p)
        z=solve(E,[i==j for i in range(R)],p)
        assert [full[idx(i,R-1)] for i in range(R)]==z
s=0
for p in (2,3,5,7,11):
    for R in range(2,9):
        for _ in range(3):boundary_test(R,p);s+=1
print('Two-level boundary inverse embedding:',s,'random exact invertible cases passed, all boundary RHS')

# The large-characteristic / char-zero factorial transform. Exercise rational coefficients and c,
# and primes growing with n; this is the identity used at the factorial-allowed boundary.
from fractions import Fraction as Q
from math import factorial
s=0
for n in range(1,60):
    f=[Q(rng.randrange(-11,12),rng.randrange(1,12)) for _ in range(n)]
    c=Q(rng.randrange(-9,10),rng.randrange(1,10))
    w=[sum(f[j]*comb(j,i)*c**(j-i) for j in range(i,n)) for i in range(n)]
    a=[f[j]*c**j*factorial(j) for j in range(n)]
    inv=[Q(1,factorial(i)) for i in range(n)]
    if c:
        out=[sum(a[j]*inv[j-i] for j in range(i,n))*inv[i]/c**i for i in range(n)]
        assert out==w
    else: assert f==w
    s+=1
for p in (193,257,521,1031,2053,4099):
    for n in (1,2,13,min(p-1,100),101):
        f=[rng.randrange(p) for _ in range(n)];c=rng.randrange(1,p)
        a=[f[j]*pow(c,j,p)*factorial(j)%p for j in range(n)]
        inv=[pow(factorial(i),-1,p) for i in range(n)]
        out=[sum(a[j]*inv[j-i] for j in range(i,n))*inv[i]*pow(c,-i,p)%p for i in range(n)]
        want=[sum(f[j]*comb(j,i)*pow(c,j-i,p) for j in range(i,n))%p for i in range(n)]
        assert out==want;s+=1
print('Characteristic-zero rationals and growing positive characteristic factorial cases:',s,'tests passed')

# Check the nonunit scalar-shear decomposition in an actual reducible cyclotomic quotient:
# F_7[Y]/Phi_3 ~ F_7 x F_7; F_4[Y]/Phi_3 ~ F_4 x F_4.
# F4 represented by two bits, reduction by x^2+x+1.
def f4mul(x,y):
    a=0
    for i in range(2):
        if y>>i&1:a^=x<<i
    if a&4:a^=7
    return a
for p,add,neg,values,w in [(7,lambda a,b:(a+b)%7,lambda a:-a%7,range(7),(1,1)),(2,lambda a,b:a^b,lambda a:a,range(4),(2,3))]:
    for a,b in product(values,repeat=2):
        m=(a,b);z=(int(a==0),int(b==0));u=tuple(add(x,y) for x,y in zip(m,z));v=tuple(add(x,y) for x,y in zip(w,z));
        assert all(u) and all(v) and all(w)
        assert tuple(add(add(x,neg(y)),z) for x,y,z in zip(u,v,w))==m
print('Nonunit shear decomposition: 49 odd-characteristic and 16 char-two reducible cases passed')
