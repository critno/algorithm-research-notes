from itertools import product, combinations
from fractions import Fraction
from collections import defaultdict
import random
rng=random.Random(913489)

def idx(shape):return list(product(*(range(x) for x in shape)))
def phi_degree(q,p):return q-q//p
class E:
    def __init__(self,q,p,mod):self.q=q;self.p=p;self.mod=mod;self.d=q//p;self.e=q-self.d;self.zero=(0,)*self.e
    def add(self,a,b):return tuple((x+y)%self.mod for x,y in zip(a,b))
    def scale(self,a,s):return tuple(x*s%self.mod for x in a)
    def reduce(self,a):
        v=[0]*self.q
        for i,x in enumerate(a):v[i%self.q]=(v[i%self.q]+x)%self.mod
        for r in range(self.d):
            z=v[self.e+r]
            for t in range(self.p-1):v[r+t*self.d]=(v[r+t*self.d]-z)%self.mod
        return tuple(v[:self.e])
    def root_scale(self,a,t):
        v=[0]*self.q
        for i,x in enumerate(a):v[(i+t)%self.q]=x
        return self.reduce(v)
    def mul(self,a,b):
        v=[0]*(2*self.e-1)
        for i,x in enumerate(a):
            for j,y in enumerate(b):v[i+j]=(v[i+j]+x*y)%self.mod
        return self.reduce(v)
    def gram(self,a):
        return tuple(sum((self.q*((i+j)%self.q==0)-self.d*((i+j)%self.d==0))*v for j,v in enumerate(a))%self.mod for i in range(self.e))
    def gram_inv(self,y):
        x=[0]*self.e
        for r in range(self.d):
            rows=list(range(r,self.e,self.d));s=(-r)%self.d;cols=list(range(s,self.e,self.d))
            matched=[((-i)%self.q,i) for i in rows if (-i)%self.q<self.e]
            missing_rows=[i for i in rows if (-i)%self.q>=self.e]
            if missing_rows:S=-y[missing_rows[0]]*pow(self.d,-1,self.mod)%self.mod
            else:S=sum(y[i] for i in rows)*pow(self.d,-1,self.mod)%self.mod
            for j,i in matched:x[j]=(y[i]+self.d*S)*pow(self.q,-1,self.mod)%self.mod
            missing_cols=set(cols)-{j for j,i in matched}
            if missing_cols:
                assert len(missing_cols)==1
                x[next(iter(missing_cols))]=(S-sum(x[j] for j,i in matched))%self.mod
        out=tuple(x);assert self.gram(out)==y
        return out

def fft(v,shape,axis,ext,inv=False):
    r=shape[axis];out={};assert ext.q%r==0
    for a in idx(shape):
        z=ext.zero
        for j in range(r):
            b=list(a);b[axis]=j
            z=ext.add(z,ext.root_scale(v[tuple(b)],(-1 if inv else 1)*a[axis]*j*(ext.q//r)))
        out[a]=ext.scale(z,pow(r,-1,ext.mod)) if inv else z
    return out

def fft_all(v,shape,ext,inv=False):
    for ax,r in enumerate(shape):
        if r>1:v=fft(v,shape,ax,ext,inv)
    return v

def extract(v,shape,ax,ext,transpose_inverse=False):
    q=shape[ax];assert q==ext.q;d=ext.d;p=ext.p;mod=ext.mod
    reduced=list(shape);reduced[ax]=d;reduced=tuple(reduced)
    primitive=list(shape);primitive[ax]=1;primitive=tuple(primitive)
    res={};br={}
    for a in idx(primitive):
        u=[0]*ext.e
        for r in range(d):
            old=[]
            for t in range(p):
                b=list(a);b[ax]=r+t*d;old.append(v[tuple(b)])
            s=sum(old)%mod
            if transpose_inverse:s=s*pow(p,-1,mod)%mod
            b=list(a);b[ax]=r;res[tuple(b)]=s
            for t in range(p-1):u[r+t*d]=(old[t]-(s if transpose_inverse else old[-1]))%mod
        br[a]=tuple(u)
    if transpose_inverse:
        br={a:ext.gram_inv(u) for a,u in br.items()}
        br=fft_all(br,primitive,ext,True)
        br={a:ext.gram(u) for a,u in br.items()}
    else:br=fft_all(br,primitive,ext)
    return res,reduced,br,primitive

def transform(v,shape,p,mod,trans=False):
    branches=[]
    while max(shape)>1:
        ax=max(range(len(shape)),key=lambda i:shape[i]);q=shape[ax];ext=E(q,p,mod)
        r,sh,b,bsh=extract(v,shape,ax,ext,trans)
        branches.append((shape,ax,ext,bsh,b));v=r;shape=sh
    return branches,next(iter(v.values()))

def inverse(T,mod):
    branches,s=T;v={(0,)*len(branches[0][0]):s} if branches else {():s}
    for shape,ax,ext,bsh,br in reversed(branches):
        d=ext.d;p=ext.p;m=ext.mod
        br=fft_all(br,bsh,ext,True);out={}
        for a,u in br.items():
            for r in range(d):
                b=list(a);b[ax]=r;s=v[tuple(b)]
                last=(s-sum(u[r+t*d] for t in range(p-1)))*pow(p,-1,m)%m
                for t in range(p):
                    b=list(a);b[ax]=r+t*d;out[tuple(b)]=(last+(u[r+t*d] if t<p-1 else 0))%m
        v=out
    return v

def Tmul(T,U,mod):
    out=[]
    for (sh,ax,E,bsh,b),(_,_,_,_,c) in zip(T[0],U[0]):out.append((sh,ax,E,bsh,{a:E.mul(b[a],c[a]) for a in b}))
    return out,T[1]*U[1]%mod

def Tdot(T,U,mod):
    z=T[1]*U[1]
    for (*_,b),(*_,c) in zip(T[0],U[0]):
        for a in b:z+=sum(x*y for x,y in zip(b[a],c[a]))
    return z%mod

def random_target(T,mod):
    return ([(sh,ax,E,bsh,{a:tuple(rng.randrange(mod) for _ in range(E.e)) for a in b}) for sh,ax,E,bsh,b in T[0]],rng.randrange(mod))

def rank(a,shape):
    return int(sum((Fraction(2*i,n) for i,n in zip(a,shape)),Fraction()))

def test_shape(shape,p,mod):
    coords=idx(shape);f={a:rng.randrange(mod) for a in coords};g={a:rng.randrange(mod) for a in coords}
    T=transform(f,shape,p,mod);U=transform(g,shape,p,mod)
    assert sum(E.e*len(b) for sh,ax,E,bsh,b in T[0])+1==len(coords)
    assert inverse(T,mod)==f
    exact=inverse(Tmul(T,U,mod),mod);want={a:0 for a in coords};trunc={a:0 for a in coords}
    for a,b in product(coords,repeat=2):
        cc=tuple(x+y for x,y in zip(a,b));c=tuple(x%n for x,n in zip(cc,shape));want[c]=(want[c]+f[a]*g[b])%mod
        if all(x<n for x,n in zip(cc,shape)):trunc[cc]=(trunc[cc]+f[a]*g[b])%mod
    assert exact==want
    # Coordinate transpose of the inverse map uses Gram^-1, E-Fourier^-1, Gram.
    V=random_target(T,mod);h=inverse(V,mod);TT=transform(g,shape,p,mod,trans=True)
    assert Tdot(TT,V,mod)==sum(g[a]*h[a] for a in coords)%mod
    # All rank-channel pairs, select exactly the two allowed output indices; use actual branch arithmetic.
    ranks=range(2*len(shape)+1);Tf=[];Tg=[]
    for r in ranks:
        Tf.append(transform({a:f[a] if rank(a,shape)==r else 0 for a in coords},shape,p,mod))
        Tg.append(transform({a:g[a] if rank(a,shape)==r else 0 for a in coords},shape,p,mod))
    out={a:0 for a in coords}
    for r,t in product(ranks,repeat=2):
        if r+t>max(ranks):continue
        v=inverse(Tmul(Tf[r],Tg[t],mod),mod)
        for a in coords:
            if r+t in (rank(a,shape),rank(a,shape)-1):out[a]=(out[a]+v[a])%mod
    assert out==trunc

cases=[((2,2,2),2,3),((4,2,2),2,3),((8,2),2,3),((4,4),2,5),((4,4,2),2,7),((9,3),3,2),((9,3),3,7),((3,3,3),3,2),((9,3,3),3,5),((5,5),5,2),((5,5),5,11),((4,8),2,3)]
for sh,p,c in cases:
    test_shape(sh,p,c);print('OK',sh,'prime',p,'char',c)
print('All exact CRT / inverse / transpose / pointwise multiplication and full rank-filtered truncation tests passed:', len(cases),'cases.')

# Weighted projection DP: compare exact cardinality/length/rounded-score counts to exhaustive subsets.
for case in range(100):
    d=rng.randrange(2,9);b=rng.randrange(0,d+1);lengths=[rng.randrange(1,12) for _ in range(d)];scores=[rng.randrange(-30,31) for _ in range(d)];cap=rng.randrange(1,40);threshold=rng.randrange(-30,31)
    dp={(0,0,0):1}
    for l,z in zip(lengths,scores):
        nxt=defaultdict(int,dp)
        for (c,L,Z),v in dp.items():
            if c<b and L+l<=cap:nxt[c+1,L+l,Z+z]+=v
        dp=nxt
    count=sum(v for (c,L,Z),v in dp.items() if c==b and L<=cap);bad=sum(v for (c,L,Z),v in dp.items() if c==b and L<=cap and Z>threshold)
    subsets=[I for I in combinations(range(d),b) if sum(lengths[i] for i in I)<=cap]
    assert (count,bad)==(len(subsets),sum(sum(scores[i] for i in I)>threshold for I in subsets))
print('Weighted conditional sampling DP count: 100 exact exhaustive cases passed.')
