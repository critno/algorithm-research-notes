import random,itertools
from collections import Counter

class Parser:
    def __init__(self):self.ids={};self.val={}
    def label(self,k,v):
        if k not in self.ids:
            a=len(self.ids)+1;self.ids[k]=a;self.val[a]=v
        return self.ids[k]
    def starts(self,a,force=True):
        r=4
        x=[node[0] for node in a]
        if force:x=[(1<<60)+i for i in range(r+1)]+x
        for _ in range(r):
            y=[]
            for u,v in zip(x,x[1:]):
                p=((u^v)&-(u^v)).bit_length()-1
                y.append(2*p+((v>>p)&1))
            x=y
        if force:
            c=x[1:]
            return [0]+[i for i in range(2,len(a)-1) if c[i-1]>c[i]<c[i+1]]
        # x[0] corresponds to physical position r in a
        return [i for i in range(max(2,r+1),len(a)-1) if x[i-r-1]>x[i-r]<x[i-r+1]]
    def parse(self,t):
        A=[(self.label(('c',x),x),i,i+1) for i,x in enumerate(t)]
        layers=[];j=0
        while A:
            B=[];runs=[];i=0
            while i<len(A):
                k=i+1
                while k<len(A) and A[k][0]==A[i][0]:k+=1
                a=A[i][0];B.append((self.label(('r',j,a,k-i),self.val[a]*(k-i)),A[i][1],A[k-1][2]))
                runs.append((i,k));i=k
            layers.append((A,B,runs))
            if len(B)==1:break
            A1=[];st=self.starts(B)+[len(B)]
            for i,k in zip(st,st[1:]):
                rhs=tuple(x[0] for x in B[i:k])
                A1.append((self.label(('b',j,rhs),''.join(self.val[x] for x in rhs)),B[i][1],B[k-1][2]))
            A=A1;j+=1
        return t,layers
    def desc_top(self,X,l,r):
        t,lay=X;left=[];right=[];j=0
        l0,r0=l,r
        while True:
            A,B,runs=lay[j]
            a=[x for x in A if l<=x[1] and x[2]<=r]
            assert a[0][1]==l and a[-1][2]==r
            if all(x[0]==a[0][0] for x in a):
                group=(a[0][0],len(a)); groups=left+[group]+right
                return groups,('A',j,l-l0,r-l0,a[0][0],len(a))
            i=1
            while i<len(a) and a[i][0]==a[0][0]:i+=1
            k=len(a)-1
            while k>0 and a[k-1][0]==a[-1][0]:k-=1
            left.append((a[0][0],i));right.insert(0,(a[-1][0],len(a)-k))
            x,y=a[i-1][2],a[k][1]
            mid=[v for v in B if x<=v[1] and v[2]<=y]
            starts=self.starts(mid,False)
            if len(starts)<2:
                groups=left+[(v[0],1) for v in mid]+right
                return groups,('B',j,x-l0)
            h,z=starts[0],starts[-1]
            left.extend((v[0],1) for v in mid[:h])
            right=[(v[0],1) for v in mid[z:]]+right
            l,r=mid[h][1],mid[z][1];j+=1

stats=Counter()
def validate_anchor(P,U,s,x,tag,Q):
    t,layers=U
    assert t[s:s+len(x)]==x
    if tag[0]=='B':
        _,j,cut=tag;A,B,_=layers[j]
        p=s+cut;bounds=[0]+[v[2] for v in B]
        assert p in bounds
        i=bounds.index(p);a=bounds[max(0,i-Q)];b=bounds[min(len(B),i+Q)]
        assert a<=s and s+len(x)<=b,(t,x,s,tag,Q,a,b)
        stats['B']+=1;return cut
    _,j,lo,hi,Y,k=tag;A,B,runs=layers[j]
    w=P.val[Y];p=len(w);assert hi-lo==k*p
    start=s+lo;end=s+hi
    i=next(a for a,z in enumerate(B) if z[1]<=start and z[2]>=end)
    b=B[i];u,v=runs[i]
    assert all(z[0]==Y for z in A[u:v])
    L=x[:lo]
    compat=len(L)<=Q*p and (not L or (w*Q).endswith(L))
    if not compat:
        cut=lo;offset=(start-b[1])//p
        assert offset<Q,(t,x,tag,Q,start,b)
        stats['A_left']+=1
    else:
        cut=hi;shift=0
        while (b[2]-(s+hi))//p>Q:
            s+=p;shift+=1;assert t[s:s+len(x)]==x,(t,x,tag,Q,s)
        offset=(s+hi-b[1])//p
        assert v-u-offset<=Q
        stats['A_right']+=1
        if shift:stats['shifted_cases']+=1;stats['shifts']+=shift
    a=A[max(0,u-Q)][1];z=A[min(len(A)-1,v-1+Q)][2]
    assert a<=s and s+len(x)<=z,(t,x,tag,Q,a,z,s)
    assert offset<=Q or v-u-offset<=Q
    return cut

P=Parser();rng=random.Random(420)
def check(t,s,u,r,x):
    T=P.parse(t);U=P.parse(u)
    a,tag=P.desc_top(T,s,s+len(x));b,g=P.desc_top(U,r,r+len(x))
    assert a==b and tag==g,(t,u,s,r,x,a,b,tag,g)
    q=len(a)+2
    # q is deliberately the actual finite description size plus constant, not a huge global bound.
    assert validate_anchor(P,T,s,x,tag,q)==validate_anchor(P,U,r,x,tag,q)
    stats['pairs']+=1
for n in range(1,9):
 for xs in itertools.product('ab',repeat=n):
  x=''.join(xs)
  a=''.join(rng.choice('ab') for _ in range(7));b=''.join(rng.choice('ab') for _ in range(9))
  c=''.join(rng.choice('abc') for _ in range(10));d=''.join(rng.choice('abc') for _ in range(8))
  check(a+x+b,len(a),c+x+d,len(c),x)
for _ in range(1800):
  w=''.join(rng.choice('abc') for _ in range(rng.randint(1,15)))
  # Long periodic top layers and arbitrary clipped phases.
  t='c'+w*rng.randint(20,80)+'a'
  l=rng.randrange(1,len(t)-1);r=rng.randrange(l+1,len(t))
  x=t[l:r]
  a='b'+w*rng.randint(3,10);b=w*rng.randint(4,15)+'c'
  check(t,l,a+x+b,len(a),x)
for _ in range(1200):
  x=''.join(rng.choice('abc') for _ in range(rng.randint(1,180)))
  a=''.join(rng.choice('abcd') for _ in range(20));b=''.join(rng.choice('abcd') for _ in range(30))
  c=''.join(rng.choice('abcd') for _ in range(25));d=''.join(rng.choice('abcd') for _ in range(15))
  check(a+x+b,len(a),c+x+d,len(c),x)
# Focus adversarial periodic case: both occurrences well inside a long run.
for p in range(1,20):
  w=''.join(rng.choice('abcd') for _ in range(p))
  t='d'+w*120+'e';u='z'+w*140+'f'
  for k in range(1,30):
    x=w*k
    check(t,1+20*p,u,1+35*p,x)
print("Anchor split/common description:",dict(stats))
print("Scope: explicit static parse and existential anchor proof with per-fragment q; not CGP dynamic backend.")
