from math import ceil
from itertools import product
from functools import lru_cache
import random
from check_subset_uniform import generate
rng=random.Random(831174)

class Packed:
    def __init__(self,p,m):self.p=p;self.m=m;self.b=(p-1).bit_length();self.mask=(1<<self.b)-1
    def pack(self,v):return sum(x<<(i*self.b) for i,x in enumerate(v))
    def unpack(self,x,n=None):return [(x>>(i*self.b))&self.mask for i in range(self.m if n is None else n)]
    @lru_cache(maxsize=None)
    def gate(self,a,u,b,v):
        # Test the actual lookup semantics, caching only visited keys for small tests.
        return self.pack([(a*x+b*y)%self.p for x,y in zip(self.unpack(u),self.unpack(v))])
    def add(self,u,v):return self.gate(1,u,1,v)
    def scale(self,u,a):return self.gate(a,u,0,0)
    def seg(self,x,start,length):return (x>>(start*self.b))&((1<<(length*self.b))-1)
    def put(self,x,start,length,y):
        mask=((1<<(length*self.b))-1)<<(start*self.b)
        return (x&~mask)|((y<<(start*self.b))&mask)
    def read_chunks(self,words,start,count):
        j,r=divmod(start,self.m);first=min(count,self.m-r);x=self.seg(words[j],r,first)
        if count>first:x|=self.seg(words[j+1],0,count-first)<<(first*self.b)
        return x
    def write_chunks(self,words,start,count,x):
        j,r=divmod(start,self.m);first=min(count,self.m-r);words[j]=self.put(words[j],r,first,x)
        if count>first:words[j+1]=self.put(words[j+1],0,count-first,x>>(first*self.b))

class Trace:
    def __init__(self,W,M,p):self.W=W;self.M=M;self.p=p;self.num=W*M+1;self.zero=W*M;self.gates=[]
    def gate(self,a,u,b,v):
        ix=self.num;self.num+=1;self.gates.append((a%self.p,u,b%self.p,v));return ix
    def lin(self,terms):
        z=self.zero
        for a,u in terms:z=self.gate(1,z,a,u)
        return z
    def zeta(self,arr):
        arr=list(arr);d=(len(arr)-1).bit_length()
        for bit in range(d):
            for x in range(len(arr)):
                if x>>bit&1:arr[x]=self.gate(1,arr[x],1,arr[x^(1<<bit)])
        return arr
    def direct(self):self.out=[u for j in range(self.W) for u in self.zeta(range(j*self.M,(j+1)*self.M))];return self
    def repair(self,P,domain,s,threshold,root):
        p=self.p;nodes=[pow(root,j,p) for j in range(self.W)];assert len(set(nodes))==self.W
        av=[[self.zero]*self.M for _ in range(s)]
        def product_poly(a,b):
            c=[0]*(len(a)+len(b)-1)
            for i,x in enumerate(a):
                for j,y in enumerate(b):c[i+j]=(c[i+j]+x*y)%p
            return c
        for v in domain:
            js=[j for j,mask in enumerate(P) if (v&mask).bit_count()>threshold];terms=[[] for _ in range(s)]
            for j in js:
                basis=[1];den=1
                for ell in js:
                    if ell!=j:basis=product_poly(basis,[-nodes[ell],1]);den=den*(nodes[j]-nodes[ell])%p
                for i,b in enumerate(basis):terms[i].append((b*pow(den,-1,p)%p,j*self.M+v))
            for i in range(s):av[i][v]=self.lin(terms[i])
        qa=[self.zeta(v) for v in av];self.out=[]
        for j,mask in enumerate(P):
            z=[self.lin([(pow(nodes[j],i,p),av[i][v]) for i in range(s)]) for v in range(self.M)]
            w=[self.gate(1,j*self.M+v,-1,z[v]) if (v&mask).bit_count()<=threshold else self.zero for v in range(self.M)]
            w=self.zeta(w)
            self.out.extend([self.lin([(1,w[v])]+[(pow(nodes[j],i,p),qa[i][v]) for i in range(s)]) for v in range(self.M)])
        return self
    def run(self,inputs,pack):
        v=list(inputs)+[0]
        for a,u,b,w in self.gates:v.append(pack.gate(a,v[u],b,v[w]))
        return [v[i] for i in self.out]
    def adjoint(self,outputs,pack):
        v=[0]*self.num
        for i,x in zip(self.out,outputs):v[i]=pack.add(v[i],x)
        for k,(a,u,b,w) in reversed(list(enumerate(self.gates,self.W*self.M+1))):
            v[u]=pack.add(v[u],pack.scale(v[k],a));v[w]=pack.add(v[w],pack.scale(v[k],b))
        return v[:self.W*self.M]

def groups(ranks,m):
    for start in range(0,len(ranks),m):
        active=ranks[start:start+m];r=1<<(len(active)-1).bit_length();yield active,r,m//r

def runs(ranks,H,tr,pack):
    B=ceil(H/tr.W)
    for active,r,bpack in groups(ranks,pack.m):
        for b in range(0,B,bpack):
            # explicit mapping from one lane block to (rank group, independent slice batch)
            yield active,r,bpack,b

def forward_band(f,d,h,ranks,tr,pack,table):
    H=1<<h;M=1<<d
    for active,r,bpack,b in runs(ranks,H,tr,pack):
        inp=[0]*(tr.W*M)
        for u in range(bpack):
            for j in range(tr.W):
                sl=(b+u)*tr.W+j
                if sl>=H:continue
                for v in range(M):
                    x=sl*M+v;rank=x.bit_count()
                    if rank in active:
                        lane=u*r+rank-active[0]
                        inp[j*M+v]=pack.put(inp[j*M+v],lane,1,f[x])
        out=tr.run(inp,pack)
        for u in range(bpack):
            for j in range(tr.W):
                sl=(b+u)*tr.W+j
                if sl>=H:continue
                for v in range(M):
                    x=sl*M+v;segment=pack.seg(out[j*M+v],u*r,len(active))
                    pack.write_chunks(table[x],active[0],len(active),segment)

def reverse_band(out,d,h,ranks,tr,pack,result):
    H=1<<h;M=1<<d
    for active,r,bpack,b in runs(ranks,H,tr,pack):
        adj=[0]*(tr.W*M)
        for u in range(bpack):
            for j in range(tr.W):
                sl=(b+u)*tr.W+j
                if sl>=H:continue
                for v in range(M):
                    x=sl*M+v;segment=pack.read_chunks(out[x],active[0],len(active))
                    adj[j*M+v]=pack.put(adj[j*M+v],u*r,len(active),segment)
        inp=tr.adjoint(adj,pack)
        for u in range(bpack):
            for j in range(tr.W):
                sl=(b+u)*tr.W+j
                if sl>=H:continue
                for v in range(M):
                    x=sl*M+v;rank=x.bit_count()
                    if rank in active:
                        lane=u*r+rank-active[0]
                        result[x]=(result[x]+pack.seg(inp[j*M+v],lane,1))%pack.p

def slice_zeta(a,d,h,pack,transpose=False):
    N=len(a)
    for i in range(d,d+h):
        for v in range(N):
            if v>>i&1:
                to,fr=(v^(1<<i),v) if transpose else (v,v^(1<<i))
                a[to]=[pack.add(x,y) for x,y in zip(a[to],a[fr])]

def eval_rz(f,d,h,bands,pack):
    N=1<<(d+h);k=d+h;table=[[0]*ceil((k+1)/pack.m) for _ in range(N)]
    for ranks,tr in bands:forward_band(f,d,h,ranks,tr,pack,table)
    slice_zeta(table,d,h,pack)
    return table

def adj_rz(out,d,h,bands,pack):
    out=[row[:] for row in out];slice_zeta(out,d,h,pack,True);result=[0]*len(out)
    for ranks,tr in bands:reverse_band(out,d,h,ranks,tr,pack,result)
    return result

def direct_rz(f,k,p):
    a=[[0]*(k+1) for _ in f]
    for x,v in enumerate(f):a[x][x.bit_count()]=v
    for i in range(k):
        for x in range(len(f)):
            if x>>i&1:a[x]=[(a[x][j]+a[x^(1<<i)][j])%p for j in range(k+1)]
    return a

def canon(a,pack,n):return [pack.pack(a[i:i+pack.m]) for i in range(0,n,pack.m)]
def raw(a,pack,n):return [v for w in a for v in pack.unpack(w)][:n]

# Actual Kronecker product and lane compression demonstration. Python's big integers only
# substitute for the already-proved O(polylog k) word-limb arithmetic here.
def rank_product(u,v,pack,k):
    p=pack.p;B=((k+1)*(p-1)**2).bit_length()
    # Dilation table semantics per packed word, then join at B-bit coefficient boundaries.
    def dilate(words):
        x=0
        for j,w in enumerate(words):
            value=sum(c<<(i*B) for i,c in enumerate(pack.unpack(w)))
            x|=value<<(j*pack.m*B)
        return x
    x=dilate(u)*dilate(v);mask=(1<<B)-1
    coeff=[((x>>(i*B))&mask)%p for i in range(k+1)]
    return canon(coeff,pack,k+1)

def solve(f,g,d,h,bands,pack):
    k=d+h;N=len(f);u=eval_rz(f,d,h,bands,pack);v=eval_rz(g,d,h,bands,pack)
    P=[rank_product(x,y,pack,k) for x,y in zip(u,v)]
    Q=[canon([(-1 if s.bit_count()%2 else 1)*x%pack.p for x in raw(P[s],pack,k+1)[::-1]],pack,k+1) for s in range(N-1,-1,-1)]
    z=adj_rz(Q,d,h,bands,pack)
    return [(-1 if x.bit_count()%2 else 1)*z[(N-1)^x]%pack.p for x in range(N)]

for p,d,h,m,W,repair in [(101,6,5,4,12,True),(2,4,3,4,3,False),(3,4,3,8,3,False),(7,5,3,4,3,False)]:
    M=1<<d;k=d+h;N=1<<k;pack=Packed(p,m);direct=Trace(W,M,p).direct()
    if repair:
        D,projs,_,_=generate(d,3,2,W,7,1);tail=Trace(W,M,p).repair(projs,D,7,1,2)
        bands=[([0],tail),([1,2],tail),(list(range(3,8)),direct),(list(range(8,k+1)),direct)]
    else:bands=[([0,1,2],direct),(list(range(3,k)),direct),([k],direct)]
    f=[rng.randrange(p) for _ in range(N)];g=[rng.randrange(p) for _ in range(N)]
    table=eval_rz(f,d,h,bands,pack)
    assert [raw(row,pack,k+1) for row in table]==direct_rz(f,k,p)
    adj=[canon([rng.randrange(p) for _ in range(k+1)],pack,k+1) for _ in range(N)]
    adjf=adj_rz(adj,d,h,bands,pack)
    assert sum(sum(a*b for a,b in zip(raw(x,pack,k+1),raw(y,pack,k+1))) for x,y in zip(table,adj))%p==sum(a*b for a,b in zip(f,adjf))%p
    out=solve(f,g,d,h,bands,pack);want=[]
    for S in range(N):
        z=0;A=S
        while True:
            z=(z+f[A]*g[S^A])%p
            if A==0:break
            A=(A-1)&S
        want.append(z)
    assert out==want
    print(f'p={p}, N={N}, lanes={m}, slices={1<<h}, W={W}, repair={repair}: packed rank + exact reverse transpose + complete subset result PASS')
