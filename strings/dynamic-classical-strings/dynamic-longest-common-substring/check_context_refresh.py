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
def signature(x,ids):
    return x[0],tuple(ids[x[1]:x[2]])
def common_boundary(A,oldids,AA,newids):
    a=[signature(x,oldids) for x in A];b=[signature(x,newids) for x in AA]
    p=0
    while p<min(len(a),len(b)) and a[p]==b[p]:p+=1
    q=0
    while q<min(len(a),len(b))-p and a[len(a)-1-q]==b[len(b)-1-q]:q+=1
    return p,q
def parent_band(A,B,runs,p,s):
    if p:
        left=p-1
        while left>0 and A[left-1][0]==A[p-1][0]:left-=1
    else:left=0
    if s:
        right=len(A)-s+1
        while right<len(A) and A[right][0]==A[len(A)-s][0]:right+=1
    else:right=len(A)
    a=sum(1 for u,v in runs if v<=left);b=sum(1 for u,v in runs if u>=right)
    assert a+b<=len(B)
    return a,b
def band_recs(U,ids,j,p,s,Q):
    t,layers=U
    if j>=len(layers):return {},0,0
    A,B,runs=layers[j];q=len(B)-s
    assert 0<=p<=q<=len(B)
    bounds=[0]+[z[2] for z in B]
    aid=lambda i: ids[i] if i<len(ids) else -1
    un={};bcount=acount=0
    for i,pos in enumerate(bounds):
        if p-Q<=i<=q+Q:
            bcount+=1;continue
        a,b=bounds[max(0,i-Q)],bounds[min(len(B),i+Q)]
        un[('B',j,aid(pos))]=(t[a:pos],t[pos:b])
    lo=runs[p][0] if p<len(runs) else len(A)
    hi=runs[q][0] if q<len(runs) else len(A)
    for ix,(u,v) in enumerate(runs):
        n=v-u
        cuts=set(range(0,min(Q,n)+1))|set(range(max(0,n-Q),n+1))
        if u<min(len(A),hi+Q) and v>max(0,lo-Q):
            acount+=len(cuts);continue
        a=A[max(0,u-Q)][1];b=A[min(len(A)-1,v-1+Q)][2]
        for k in cuts:
            pos=A[u+k][1] if k<n else A[v-1][2]
            un[('A',j,aid(A[u][1]),aid(pos))]=(t[a:pos],t[pos:b])
    return un,bcount,acount
P=Parser();rng=random.Random(317)
for it in range(3500):
    if it%3==0:
        w=''.join(rng.choice('abc') for _ in range(rng.randint(1,8)))
        t=rng.choice('ab')+w*rng.randint(10,140)+rng.choice('bc')
    elif it%3==1:
        t=''.join(rng.choice('abc') for _ in range(rng.randint(1,180)))
    else:
        t=''.join(c*rng.randint(1,25) for c in rng.choices('abc',k=rng.randint(1,15)))
    ids=list(range(len(t)));p=rng.randrange(len(t)+1)
    if p==len(t) or rng.randrange(2):
        u=t[:p]+rng.choice('abc')+t[p:];nid=ids[:p]+[len(t)]+ids[p:]
    else:u=t[:p]+t[p+1:];nid=ids[:p]+ids[p+1:]
    T=P.parse(t);U=P.parse(u);Q=rng.randint(1,15)
    for j in range(max(len(T[1]),len(U[1]))):
        A,B,R=T[1][j] if j<len(T[1]) else ([],[],[])
        AA,BB,RR=U[1][j] if j<len(U[1]) else ([],[],[])
        pc,sc=common_boundary(A,ids,AA,nid)
        z1=parent_band(A,B,R,pc,sc);z2=parent_band(AA,BB,RR,pc,sc)
        assert z1==z2,(j,t,u,z1,z2)
        pn,sn=z1
        old,bc,ac=band_recs(T,ids,j,pn,sn,Q)
        new,bd,ad=band_recs(U,nid,j,pn,sn,Q)
        assert old==new,(j,t,u,Q,z1, list(set(old)^set(new))[:4],[(h,old[h],new[h]) for h in old.keys()&new.keys() if old[h]!=new[h]][:3])
        c=max(len(A)-pc-sc,len(AA)-pc-sc)
        # All central runs except 2 huge boundary runs have total A mass <=c;
        # Band total A mass<=2Q plus at most two clipped runs.
        # Hence ac/ad<=2c+ (2*2+2*2+2*2)Q + constant =2c+12Q+8.
        assert max(ac,ad)<=2*c+12*Q+8,(ac,ad,c,Q)
        stats['layers']+=1;stats['unchanged_anchor_records']+=len(old)
        stats['affected_A_records']+=ac+ad;stats['affected_B_records']+=bc+bd
        stats['max_central_A_nodes']=max(stats['max_central_A_nodes'],c)
    stats['edits']+=1
print("Local band refresh test:",dict(stats))
print("Scope: full old/new parse reconstructions to check preservation outside affected bands and A-cut count. Not timed incremental parse or CGP backend.")
