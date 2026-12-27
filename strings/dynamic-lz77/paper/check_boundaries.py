import itertools,random

class Parser:
    def __init__(self):
        self.keys={};self.values={}
    def label(self,key,value):
        if key not in self.keys:
            a=len(self.keys)+1;self.keys[key]=a;self.values[a]=value
        return self.keys[key]
    def starts(self,seq):
        a=[x[0] for x in seq]
        c=[None]
        for x,y in zip(a,a[1:]):
            z=x^y;p=(z&-z).bit_length()-1
            c.append((p,(y>>p)&1))
        return [0]+[i for i in range(2,len(a)-1) if c[i-1]>c[i]<c[i+1]]
    def parse(self,t):
        node=lambda a,l,r:(a,l,r)
        A=[node(self.label(('char',c),c),i,i+1) for i,c in enumerate(t)]
        layers=[];rules={};first={}
        def note(x):
            first[x[0]]=min(first.get(x[0],x[1]),x[1])
        for x in A:note(x)
        j=0
        while A:
            B=[];i=0
            while i<len(A):
                k=i+1
                while k<len(A) and A[i][0]==A[k][0]:k+=1
                a=A[i][0];y=self.label(('run',j,a,k-i),self.values[a]*(k-i))
                x=node(y,A[i][1],A[k-1][2]);B.append(x);note(x)
                if k-i>=2:rules[y]=[len(self.values[a])]
                i=k
            layers.append((A,B))
            if len(B)==1:break
            starts=self.starts(B)+[len(B)]
            A=[]
            for i,k in zip(starts,starts[1:]):
                ids=tuple(x[0] for x in B[i:k]);y=self.label(('block',j,ids),''.join(self.values[a] for a in ids))
                x=node(y,B[i][1],B[k-1][2]);A.append(x);note(x)
                offs=[];w=0
                for a in ids[:-1]:w+=len(self.values[a]);offs.append(w)
                rules[y]=offs
            j+=1
        return t,layers,rules,first
    def desc(self,T,l,r):
        t,lay,_,_=T;left=[];right=[];j=0
        while l<r:
            A,B=lay[j]
            a=[x for x in A if l<=x[1] and x[2]<=r]
            assert a and a[0][1]==l and a[-1][2]==r
            if all(x[0]==a[0][0] for x in a):
                left.append((a[0][0],len(a)));break
            i=1
            while i<len(a) and a[i][0]==a[0][0]:i+=1
            k=len(a)-1
            while k>0 and a[k-1][0]==a[-1][0]:k-=1
            left.append((a[0][0],i));right.insert(0,(a[-1][0],len(a)-k))
            L=a[i-1][2];R=a[k][1]
            b=[x for x in B if L<=x[1] and x[2]<=R]
            if not b:break
            starts=self.starts(b)
            starts=[t for t in starts if 2<=t<len(b)-1]
            if len(starts)<2:
                left.extend((x[0],1) for x in b);break
            h,p=starts[0],starts[-1]
            left.extend((x[0],1) for x in b[:h])
            right=[(x[0],1) for x in b[p:]]+right
            l,r=b[h][1],b[p][1];j+=1
        return tuple(left+right)
    def first(self,T,p,desc):
        t,_,rules,first=T
        if len(p)==1:return t.find(p)
        cuts=[];a=0
        for x,k in desc:
            u=len(self.values[x])
            if k>1:cuts.append(a+u)
            a+=k*u;cuts.append(a)
        cuts=[x for x in cuts if 0<x<len(p)]
        ans=len(t)+1
        for y,offs in rules.items():
            v=self.values[y]
            for b in offs:
                for j in cuts:
                    if b-j>=0 and b-j+len(p)<=len(v) and v[b-j:b-j+len(p)]==p:
                        ans=min(ans,first[y]+b-j)
        return -1 if ans>len(t) else ans

def check(P,T,V):
    n=len(T[0]);cnt=0
    for i in range(n):
        for j in range(i+1,n+1):
            p=T[0][i:j];a=P.desc(T,i,j)
            assert ''.join(P.values[x]*k for x,k in a)==p
            z=V[0].find(p);q=P.first(V,p,a)
            assert z==q,(T[0],V[0],p,z,q,a)
            if z>=0: assert a==P.desc(V,z,z+len(p)),(T[0],V[0],p,a,P.desc(V,z,z+len(p)))
            cnt+=1
    return cnt

count=0;P=Parser()
for n in range(1,9):
    for s in itertools.product('ab',repeat=n):
        t=''.join(s);T=P.parse(t)
        count+=check(P,T,T)
        for p in range(n):
            V=P.parse(t[:p]+t[p+1:])
            count+=check(P,T,V)+check(P,V,T)
rng=random.Random(753)
for _ in range(150):
    t=''.join(rng.choice('abc') for _ in range(rng.randint(10,55)))
    p=rng.randrange(len(t)+1);v=t[:p]+rng.choice('abcd')+t[p:]
    T=P.parse(t);V=P.parse(v)
    count+=check(P,T,V)+check(P,V,T)
print("LC grammar common-description consistency and earliest-boundary queries:",count,"exact comparisons passed")
print("Scope: explicit tiny parse reconstruction and brute boundary comparison; not full dynamic compressed index or runtime verification.")
