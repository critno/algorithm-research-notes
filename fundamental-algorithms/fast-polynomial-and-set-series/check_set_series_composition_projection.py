from math import factorial,comb
import random
rng=random.Random(9038152)

def sc(a,b,p):
    out=[]
    for S in range(len(a)):
        x=S;t=0
        while True:
            t+=a[x]*b[S^x]
            if not x:break
            x=(x-1)&S
        out.append(t%p)
    return out

def jp(v):return v[::-1]
def add(a,b,p):return [(x+y)%p for x,y in zip(a,b)]
def adjconv(B,z,p):return jp(sc(B,jp(z),p))

def reduce_shift(f,c,p,k):
    rem=[0]*p
    for start in reversed(range(0,len(f),p)):
        rem=[(c*x+(f[start+i] if start+i<len(f) else 0))%p for i,x in enumerate(rem)]
    # Horner Taylor shift with exact arithmetic, truncated at k.
    F=[0]*(k+1)
    for a in reversed(rem):
        F=[(a+c*F[0])%p]+[(c*F[i]+F[i-1])%p for i in range(1,k+1)]
    return F

def comp(f,G,p):
    k=(len(G)-1).bit_length();c=G[0];H=G[:];H[0]=0;F=reduce_shift(f,c,p,k)
    arr=[[factorial(i)*F[i]%p] for i in range(k+1)]
    for l in range(1,k+1):
        B=H[(1<<(l-1)):(1<<l)]
        arr=[arr[i]+sc(B,arr[i+1],p) for i in range(k-l+1)]
    return arr[0]

def projection(G,w,m,p):
    k=(len(G)-1).bit_length();c=G[0];H=G[:];H[0]=0
    W=[w[:]]
    for l in reversed(range(1,k+1)):
        half=1<<(l-1);B=H[half:2*half]
        WW=[[0]*half for _ in range(k-l+2)]
        for i,vec in enumerate(W):
            WW[i]=add(WW[i],vec[:half],p)
            WW[i+1]=add(WW[i+1],adjconv(B,vec[half:],p),p)
        W=WW
    b=[factorial(i)*x[0]%p for i,x in enumerate(W)]
    a=[sum(comb(r,i)*pow(c,r-i,p)*b[i] for i in range(min(k,r)+1))%p for r in range(min(m,p))]
    for j in range(p,m):a.append(c*a[j-p]%p)
    return a

def naive(f,G,w,m,p):
    N=len(G);u=[1]+[0]*(N-1);C=[0]*N;proj=[]
    for j in range(max(len(f),m)):
        if j<len(f):C=[(x+f[j]*v)%p for x,v in zip(C,u)]
        if j<m:proj.append(sum(x*v for x,v in zip(w,u))%p)
        u=sc(G,u,p)
    return C,proj
s=0
for p in (2,3,5,7,11,17,31):
    for k in range(0,7):
        for ctype in (0,1,2):
            m=(k+2)*7+2 if ctype!=2 else p+5
            G=[rng.randrange(p) for _ in range(1<<k)];G[0]=ctype%p
            w=[rng.randrange(p) for _ in G];f=[rng.randrange(p) for _ in range(m)]
            C,a=naive(f,G,w,m,p);CC=comp(f,G,p);aa=projection(G,w,m,p)
            assert C==CC and a==aa
            assert sum(x*y for x,y in zip(w,CC))%p==sum(x*y for x,y in zip(f,aa))%p
            # Explicitly verify G^p=c^p as set series (the reduction relation).
            u=[1]+[0]*(len(G)-1)
            for i in range(p):u=sc(G,u,p)
            assert u==[G[0]]+[0]*(len(G)-1)
            s+=1
print('Forward derivative recursion, exact reverse, constant shifts, long outer polynomial/power streams, and Frobenius reduction:',s,'cases PASS')
for p in (2,3,5,7,11):
    for k in range(0,8):
        N=1<<k;B=[rng.randrange(p) for _ in range(N)];a=[rng.randrange(p) for _ in B];z=[rng.randrange(p) for _ in B]
        y=sc(B,a,p);v=adjconv(B,z,p)
        assert sum(x*t for x,t in zip(z,y))%p==sum(x*t for x,t in zip(a,v))%p
print('Fixed subset-convolution transpose via two complements: 40 direct dot-product tests PASS')

# Fixed two-input extension: dense mixed-derivative indices and their exact adjoint.
from itertools import product
for p in (2,3,5,7):
    for k in (2,3,4,5):
        N=1<<k;G=[[rng.randrange(p) for _ in range(N)] for _ in range(2)];cs=[g[0] for g in G];H=[g[:] for g in G]
        for h in H:h[0]=0
        box=[p+2,p+1];f={(a,b):rng.randrange(p) for a,b in product(range(box[0]),range(box[1]))};ww=[rng.randrange(p) for _ in range(N)]
        # Reduce the two outer variables by X^p-c; translate reduced bivariate polynomial directly.
        rem={ab:0 for ab in product(range(p),repeat=2)}
        for (a,b),v in f.items():rem[a%p,b%p]=(rem[a%p,b%p]+v*pow(cs[0],a//p,p)*pow(cs[1],b//p,p))%p
        F={(i,j):sum(v*comb(a,i)*comb(b,j)*pow(cs[0],a-i,p)*pow(cs[1],b-j,p) for (a,b),v in rem.items() if a>=i and b>=j)%p for i in range(k+1) for j in range(k+1-i)}
        C={ij:[v*factorial(ij[0])*factorial(ij[1])%p] for ij,v in F.items()}
        for l in range(1,k+1):
            half=1<<(l-1);Bs=[h[half:2*half] for h in H]
            C={(i,j):C[i,j]+add(sc(Bs[0],C[i+1,j],p),sc(Bs[1],C[i,j+1],p),p) for i in range(k-l+1) for j in range(k-l-i+1)}
        out=C[0,0];W={(0,0):ww[:]}
        for l in reversed(range(1,k+1)):
            half=1<<(l-1);Bs=[h[half:2*half] for h in H];WW={(i,j):[0]*half for i in range(k-l+2) for j in range(k-l+2-i)}
            for (i,j),v in W.items():
                WW[i,j]=add(WW[i,j],v[:half],p);WW[i+1,j]=add(WW[i+1,j],adjconv(Bs[0],v[half:],p),p);WW[i,j+1]=add(WW[i,j+1],adjconv(Bs[1],v[half:],p),p)
            W=WW
        moments={ij:v[0]*factorial(ij[0])*factorial(ij[1])%p for ij,v in W.items()}
        reduced_mom={(a,b):sum(v*comb(a,i)*comb(b,j)*pow(cs[0],a-i,p)*pow(cs[1],b-j,p) for (i,j),v in moments.items() if i<=a and j<=b)%p for a,b in product(range(p),repeat=2)}
        proj={(a,b):reduced_mom[a%p,b%p]*pow(cs[0],a//p,p)*pow(cs[1],b//p,p)%p for a,b in f}
        powers=[]
        for j in range(2):
            v=[1]+[0]*(N-1);pw=[]
            for i in range(box[j]):pw.append(v);v=sc(v,G[j],p)
            powers.append(pw)
        naiveout=[0]*N
        for (a,b),v in f.items():
            u=sc(powers[0][a],powers[1][b],p);assert proj[a,b]==sum(x*y for x,y in zip(ww,u))%p
            naiveout=[(x+v*y)%p for x,y in zip(naiveout,u)]
        assert out==naiveout
print('Fixed bivariate outer polynomial + full moment-box projection: 16 exact cases PASS')
