import random,itertools
def lce(s,i,j):
    x=0
    while j+x<len(s) and i+x<len(s) and s[i+x]==s[j+x]: x+=1
    return x
def oracle(x):
    p=[0]*len(x); ans=0
    for i in range(1,len(x)):
        j=p[i-1]
        while j and x[j]!=x[i]: j=p[j-1]
        if x[j]==x[i]: j+=1
        p[i]=j; ans+=j>0
    return ans
def solve(s,l,r,L):
    if r-l<L: return oracle(s[l:r])
    U=[h for h in range(1,L+1) if all(s[l:l+j]!=s[l+h-j:l+h] for j in range(1,h))]
    def short(a,b):
        return sum(s[k:k+h]==s[l:l+h] for h in U for k in range(max(l+1,a-h+1),b-h+2))
    P=s[l:l+L]
    starts=[k for k in range(l+1,r-L+1) if s[k:k+L]==P]
    groups=[]
    for k in starts:
        if not groups or 2*(k-groups[-1][-1])>L: groups.append([k])
        else: groups[-1].append(k)
    merged=[]
    for group in groups:
        a,b=group[0],group[-1]
        e=min(r,b+lce(s,l,b))
        if len(group)>1:
            p=group[1]-a
            assert all(y-x==p for x,y in zip(group,group[1:]))
            A=min(r-l,p+lce(s,l,l+p))
            R=min(r,a+p+lce(s,a,a+p))
            k=R-A
            if a<=k<=b and (k-a)%p==0: e=max(e,min(r,k+lce(s,l,k)))
        assert e==max(min(r,k+lce(s,l,k)) for k in group)
        if merged and a<=merged[-1][1]: merged[-1][1]=max(merged[-1][1],e)
        else: merged.append([a,e])
    return short(l,r-1)+sum(b-a-short(a,b-1) for a,b in merged)
count=0
for n in range(1,10):
    for bits in itertools.product('01',repeat=n):
        s=''.join(bits)
        for l in range(n):
            for r in range(l+1,n+1):
                ans=oracle(s[l:r])
                for L in range(1,r-l+1):
                    assert solve(s,l,r,L)==ans,(s,l,r,L,ans)
                    count+=1
rng=random.Random(12345)
for _ in range(10000):
    n=rng.randrange(1,150); p=rng.randrange(1,n+1); motif=''.join(rng.choices('01',k=p))
    s=''.join(motif[i%p] if rng.randrange(10) else rng.choice('01') for i in range(n))
    l=rng.randrange(n);r=rng.randrange(l+1,n+1);L=rng.randrange(1,r-l+1)
    assert solve(s,l,r,L)==oracle(s[l:r])
    count+=1
print('PASS',count,'queries')
