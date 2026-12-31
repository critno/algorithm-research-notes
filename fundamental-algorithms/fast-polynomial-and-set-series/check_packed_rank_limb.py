import random,itertools
from math import ceil
rng=random.Random(65194631)
# Full small table construction: integer keys represent m lanes plus two fixed field coefficients.
for p,m in [(2,4),(3,2),(5,2)]:
    b=(p-1).bit_length();mask=(1<<b)-1;M=m*b
    tab={}
    valid=[sum(x<<(i*b) for i,x in enumerate(v)) for v in itertools.product(range(p),repeat=m)]
    for a,c,u,v in itertools.product(range(p),range(p),valid,valid):
        key=u|(v<<M)|(a<<(2*M))|(c<<(2*M+b));val=0
        for i in range(m):val|=((a*((u>>(i*b))&mask)+c*((v>>(i*b))&mask))%p)<<(i*b)
        tab[key]=val
    assert len(tab)==p**(2*m+2)
    for _ in range(1000):
        x=[rng.randrange(p) for _ in range(m)];y=[rng.randrange(p) for _ in range(m)];a,c=rng.randrange(p),rng.randrange(p)
        u=sum(z<<(i*b) for i,z in enumerate(x));v=sum(z<<(i*b) for i,z in enumerate(y));key=u|(v<<M)|(a<<(2*M))|(c<<(2*M+b));z=tab[key]
        assert [(z>>(i*b))&mask for i in range(m)]==[(a*s+c*t)%p for s,t in zip(x,y)]
    print('Complete small lane table:',p,m,len(tab),'entries verified')

def limb_mul(a,b,w):
    mask=(1<<w)-1;z=[0]*(len(a)+len(b))
    for i,x in enumerate(a):
        carry=0
        for j,y in enumerate(b):
            t=z[i+j]+x*y+carry
            assert t<(1<<(2*w+1)) # fits the chosen machine word
            z[i+j]=t&mask;carry=t>>w
        assert z[i+len(b)]==0
        z[i+len(b)]=carry
    return z

def insert(limbs,offset,val,width,w):
    # A block table result can span O(log k) limbs. No per-coefficient extraction here.
    left=width;mask=(1<<w)-1
    while left>0:
        j,r=divmod(offset,w);step=min(w-r,left)
        piece=val&((1<<step)-1)
        assert j<len(limbs)
        limbs[j]|=piece<<r;assert limbs[j]<=mask
        val>>=step;offset+=step;left-=step
    assert val==0

def read(limbs,offset,width,w):
    out=0;shift=0
    while width>0:
        j,r=divmod(offset,w);step=min(w-r,width-0)
        val=limbs[j] if j<len(limbs) else 0
        out|=((val>>r)&((1<<step)-1))<<shift
        shift+=step;offset+=step;width-=step
    return out

def prod(a,b,p,m,w):
    k=len(a);digit=(p-1).bit_length();slot=(k*(p-1)**2).bit_length();outn=2*k-1
    assert m*digit<=2*w
    assert slot<w
    def field_packs(v):return [sum(x<<(i*digit) for i,x in enumerate(v[j:j+m])) for j in range(0,k,m)]
    # Dilation / compression table created lazily for larger test dimensions; lookup semantics exact.
    dil,comp={},{}
    def encode(v):
        limbs=[0]*ceil(k*slot/w)
        for j,word in enumerate(field_packs(v)):
            n=min(m,k-j*m);key=word,n
            if key not in dil:dil[key]=sum(((word>>(i*digit))&((1<<digit)-1))<<(i*slot) for i in range(n))
            insert(limbs,j*m*slot,dil[key],n*slot,w)
        return limbs
    x=limb_mul(encode(a),encode(b),w)
    # Coefficient slots individually modulo p INSIDE the compression-table generation only.
    c=min(m,w//slot);words=[0]*ceil(outn/m)
    for j in range(0,outn,c):
        n=min(c,outn-j);raw=read(x,j*slot,n*slot,w);key=raw,n
        if key not in comp:comp[key]=sum((((raw>>(i*slot))&((1<<slot)-1))%p)<<(i*digit) for i in range(n))
        insert(words,j*digit,comp[key],n*digit,m*digit)
    return [read(words,i*digit,digit,m*digit) for i in range(outn)]

s=0
for p in (2,3,7,101,257,1009):
    for k in (5,13,27,51,128):
        for _ in range(4):
            a=[rng.randrange(p) for _ in range(k)];b=[rng.randrange(p) for _ in range(k)]
            if _==0:a=[p-1]*k;b=[p-1]*k
            m=4;w=64
            out=prod(a,b,p,m,w);want=[sum(a[i]*b[j-i] for i in range(k) if 0<=j-i<k)%p for j in range(2*k-1)]
            assert out==want;s+=1
print('Kronecker exact limb multiplication, worst carry and chunked pack/mod compression:',s,'cases PASS')
