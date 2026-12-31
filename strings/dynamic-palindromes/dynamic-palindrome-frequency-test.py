"""Test top-k center representatives and unique-center LCP threshold formula.
AP positions are explicitly sorted for testing; the theorem picks nearest k by two AP cursors.
"""
from pathlib import Path
import importlib.util
from itertools import product
from collections import Counter
from random import Random
spec=importlib.util.spec_from_file_location('scale_base',Path(__file__).with_name('dynamic-distinct-palindrome-scales.py'))
mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
pal,lcp,maxpal,Part,short_reps=mod.pal,mod.lcp,mod.maxpal,mod.Part,mod.short_reps

def reps(s,q,p,k):
    a0=max(0,p-16*q+1);b0=min(len(s)-1,p+16*q);w=s[a0:b0+1];x=p-a0;R=w[x:];out=[]
    for L in (4*q,8*q):
        if L>len(R):continue
        P=R[:L][::-1];Y=R[:2*L-1];ls=[j+L for j in range(len(Y)-L+1) if Y[j:j+L]==P]
        def emit(c):
            l,r=maxpal(w,c);l+=a0;r+=a0;st=(l+r+1)//2;out.append(((r-l+1)%2,st,r-st+1))
        if len(ls)==1:emit(2*x+ls[0]-1)
        elif ls:
            d=ls[1]-ls[0];assert ls==list(range(ls[0],ls[-1]+1,d));a=x;b=x+ls[-1]-1
            while a and w[a-1]==w[a+d-1]:a-=1
            while b+1<len(w) and w[b+1]==w[b+1-d]:b+=1
            for i in (0,1):
                cs=[2*x+l-1 for l in ls[i::2]];cs.sort(key=lambda c:abs(c-a-b))
                for c in cs[:k]:emit(c)
    return out

def check_records(s,recs,k):
    centers={}
    for p,a,n in recs:
        key=(p,2*a-(1-p));w=s[a:a+n]
        assert len(w)==n and pal(w[p:][::-1]+w)
        if key not in centers or n>len(centers[key][0]):centers[key]=(w,a)
    want=Counter(s[l:r+1] for l in range(len(s)) for r in range(l,len(s)) if pal(s[l:r+1]))
    target={w for w,c in want.items() if c>=k};have=set();order=[];lengths=Counter()
    for p in (0,1):
        ws=sorted((w,a,c) for (par,c),(w,a) in centers.items() if par==p)
        for i,(w,a,_) in enumerate(ws):
            h=lcp(ws[i-1][0],w) if i else 0
            upper=lcp(w,ws[i+k-1][0]) if i+k-1<len(ws) else 0
            for z in range(h+1,upper+1):
                half=w[:z];word=half[p:][::-1]+half
                assert word not in have and s[a-z+p:a+z]==word;have.add(word);order.append((p,half));lengths[len(word)]+=1
    assert target==have,(s,k,target-have,have-target)
    assert order==sorted(order) and lengths==Counter(map(len,target))

def check_static(s,k):
    ds=[d for i in range(len(s)) for d in short_reps(s,i)]
    q=1
    while 8*q<=len(s):
        for p in range(q-1,len(s)-1,q):ds.extend(reps(s,q,p,k))
        q*=2
    check_records(s,ds,k)

class Test:
    def __init__(self,N,k):self.N=N;self.k=k;self.s='';self.leaves=[];self.nid=0;self.parts=[];self.recs={};q=1
    def init_parts(self):
        q=1
        while 8*q<=self.N:self.parts.append(Part(q));q*=2
    def add_records(self,rid,ds):
        # Store stable center identities, right-half start leaf, recorded word and length.
        out=[]
        for p,a,n in ds:
            leaf=self.leaves[a];center=(p,leaf) if p else (p,self.leaves[a-1],leaf)
            out.append((p,leaf,n,center,self.s[a:a+n]))
        self.recs[rid]=out
    def edit(self,op,pos,c):
        old=self.s;oldL=self.leaves[:];oldg=[p.gaps() for p in self.parts]
        if op=='i':self.leaves.insert(pos,self.nid);self.s=old[:pos]+c+old[pos:];self.nid+=1
        elif op=='d':self.leaves.pop(pos);self.s=old[:pos]+old[pos+1:]
        else:self.leaves[pos]=self.nid;self.s=old[:pos]+c+old[pos+1:];self.nid+=1
        for pt,og in zip(self.parts,oldg):
            q=pt.q;pt.edit(op,pos);ng=pt.gaps();ids={i for i,p in og.items() if abs(p-pos)<=32*q+2}|{i for i,p in ng.items() if abs(p-pos)<=32*q+2}
            for i in ids:self.recs.pop((q,i),None)
            for i in ids&ng.keys():self.add_records((q,i),reps(self.s,q,ng[i],self.k))
        a={leaf:i for i,leaf in enumerate(oldL)};b={leaf:i for i,leaf in enumerate(self.leaves)}
        ids={leaf for leaf,i in a.items() if abs(i-pos)<=8}|{leaf for leaf,i in b.items() if abs(i-pos)<=8}
        for v in ids:self.recs.pop((0,v),None)
        for v in ids&b.keys():self.add_records((0,v),short_reps(self.s,b[v]))
        ds=[];center_map={}
        for group in self.recs.values():
            for p,v,n,center,w in group:
                a=b[v];assert self.s[a:a+n]==w
                assert center==((p,v) if p else (p,self.leaves[a-1],v))
                assert 2*a-(1-p)>=0
                ds.append((p,a,n))
                key=(p,2*a-(1-p));assert center_map.get(key,center)==center;center_map[key]=center
        check_records(self.s,ds,self.k)
if __name__=='__main__':
    tot=0
    for n in range(11):
        for word in product('ab',repeat=n):
            s=''.join(word)
            for k in (1,2,3,4,8):check_static(s,k);tot+=1
    print('PASS exhaustive word x threshold',tot,flush=True)
    rng=Random(20261231);total=0;mx=0
    for trial in range(32):
        t=Test(96,(2,3,4,8)[trial%4]);t.init_parts()
        for j in range(250):
            n=len(t.s)
            if n==0:op='i'
            elif n>=96:op=rng.choice('dr')
            elif j<110:op=rng.choice('iiiiir')
            else:op=rng.choice('idr')
            pos=rng.randrange(n+1 if op=='i' else n)
            c='a' if trial%3==0 else ('ab'[pos%2] if trial%3==1 else rng.choice('abc'))
            t.edit(op,pos,c);total+=1;mx=max(mx,len(t.s))
    print('PASS dynamic edits',total,'max current length',mx)
