"""Correctness test of scale-local block partitions and gap window replacements.
Uses literal scans/direct IPM rather than the asymptotic exact engines.
"""
from collections import Counter
from bisect import bisect_left,insort
from random import Random
import importlib.util
from pathlib import Path
spec=importlib.util.spec_from_file_location('local_pal_test',Path(__file__).with_name('dynamic-distinct-palindrome-test.py'))
mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
pal,lcp,maxpal=mod.pal,mod.lcp,mod.maxpal
class Part:
    def __init__(self,q):self.q=q;self.blocks=[];self.nextid=0
    def new(self,length):
        i=self.nextid;self.nextid+=1;return (i,length)
    def gaps(self):
        out={};p=-1
        for i,l in self.blocks[:-1]:p+=l;out[i]=p
        return out
    def edit(self,op,i):
        if op=='r':return
        q=self.q;n=sum(l for _,l in self.blocks)
        if n==0:
            assert op=='i' and i==0;self.blocks=[self.new(1)];return
        p=0;idx=0
        for idx,(_,l) in enumerate(self.blocks):
            if i<p+l or idx+1==len(self.blocks):break
            p+=l
        bid,l=self.blocks[idx];l+=1 if op=='i' else -1
        # New IDs for modified blocks: old gap IDs never refer to moved boundaries.
        if l>2*q:self.blocks[idx:idx+1]=[self.new(q),self.new(l-q)]
        elif l<q and len(self.blocks)>1:
            j=idx+1 if idx+1<len(self.blocks) else idx-1;a=min(j,idx);b=max(j,idx)
            total=l+self.blocks[j][1]
            if total<=2*q:self.blocks[a:b+1]=[self.new(total)] if total else []
            else:self.blocks[a:b+1]=[self.new(total//2),self.new(total-total//2)]
        elif l:self.blocks[idx]=self.new(l)
        else:self.blocks[idx:idx+1]=[]
        assert sum(x for _,x in self.blocks)==n+(1 if op=='i' else -1)
        assert all(1<=l<=2*q and (l>=q or len(self.blocks)==1) for _,l in self.blocks)

def block_reps(s,q,p):
    # Only right-centered palindromic prefix seeds in two scales.
    a0=max(0,p-16*q+1); b0=min(len(s)-1,p+16*q)
    w=s[a0:b0+1];x=p-a0;R=w[x:];out=[]
    for L in (4*q,8*q):
        if L>len(R):continue
        P=R[:L][::-1];Y=R[:2*L-1]
        ls=[j+L for j in range(len(Y)-L+1) if Y[j:j+L]==P]
        assert ls==[l for l in range(L,min(2*L,len(R)+1)) if pal(R[:l])]
        def emit(c):
            l,r=maxpal(w,c);l+=a0;r+=a0;st=(l+r+1)//2
            out.append(((r-l+1)%2,st,r-st+1))
        if len(ls)==1:emit(2*x+ls[0]-1)
        elif ls:
            d=ls[1]-ls[0];assert ls==list(range(ls[0],ls[-1]+1,d))
            a=x;b=x+ls[-1]-1
            assert all(w[j]==w[j-d] for j in range(a+d,b+1))
            while a and w[a-1]==w[a+d-1]:a-=1
            while b+1<len(w) and w[b+1]==w[b+1-d]:b+=1
            for i in (0,1):
                cs=[2*x+l-1 for l in ls[i::2]]
                if cs:emit(min(cs,key=lambda c:abs(c-a-b)))
    return out

def short_reps(s,i):
    out=[]
    for r in range(i,min(len(s),i+7)):
        if pal(s[i:r+1]):
            st=(i+r+1)//2;out.append(((r-i+1)%2,st,r-st+1))
    return out
class Test:
    def __init__(self,N):
        self.N=N;self.s='';self.leaves=[];self.nid=0;self.partitions=[];q=1
        while 8*q<=N:self.partitions.append(Part(q));q*=2
        self.recs={};self.keys=[];self.added=self.deleted=0;self.maxPerScale=0
    def drop(self,rid):
        if rid not in self.recs:return
        for key,leaf in self.recs.pop(rid):
            i=bisect_left(self.keys,key);assert self.keys[i]==key;self.keys.pop(i);self.deleted+=1
    def add(self,rid,ds):
        assert rid not in self.recs
        rs=[]
        for j,(p,a,n) in enumerate(ds):
            key=(p,self.s[a:a+n],rid,j);rs.append((key,self.leaves[a]));insort(self.keys,key);self.added+=1
        self.recs[rid]=rs
    def edit(self,op,pos,ch=''):
        old=self.s;oldleaves=self.leaves[:]
        oldgaps=[p.gaps() for p in self.partitions]
        if op=='i':self.leaves.insert(pos,self.nid);self.nid+=1;self.s=old[:pos]+ch+old[pos:]
        elif op=='d':self.leaves.pop(pos);self.s=old[:pos]+old[pos+1:]
        else:self.leaves[pos]=self.nid;self.nid+=1;self.s=old[:pos]+ch+old[pos+1:]
        for pt,og in zip(self.partitions,oldgaps):
            q=pt.q;pt.edit(op,pos);ng=pt.gaps()
            oldnear={i for i,p in og.items() if abs(p-pos)<=32*q+2}
            newnear={i for i,p in ng.items() if abs(p-pos)<=32*q+2}
            affected=oldnear|newnear
            assert (og.keys()^ng.keys())<=affected
            self.maxPerScale=max(self.maxPerScale,len(affected))
            for i in affected:self.drop((q,i))
            for i in affected&ng.keys():self.add((q,i),block_reps(self.s,q,ng[i]))
            for i in og.keys()&ng.keys()-affected:
                p0=og[i];p1=ng[i]
                assert old[max(0,p0-16*q+1):p0+16*q+1]==self.s[max(0,p1-16*q+1):p1+16*q+1]
        oldrank={leaf:i for i,leaf in enumerate(oldleaves)};newrank={leaf:i for i,leaf in enumerate(self.leaves)}
        affect={leaf for leaf,i in oldrank.items() if abs(i-pos)<=8}|{leaf for leaf,i in newrank.items() if abs(i-pos)<=8}
        assert (oldrank.keys()^newrank.keys())<=affect
        for leaf in affect:self.drop((0,leaf))
        for leaf in affect&newrank.keys():self.add((0,leaf),short_reps(self.s,newrank[leaf]))
        assert len(self.s)==len(self.leaves)<=self.N
        target={self.s[l:r+1] for l in range(len(self.s)) for r in range(l,len(self.s)) if pal(self.s[l:r+1])}
        have=set();freq=Counter();order=[]
        for p in (0,1):
            prev=''
            for parity,w,rid,j in self.keys:
                if p!=parity:continue
                key,leaf=self.recs[rid][j];assert key==(p,w,rid,j)
                a=newrank[leaf];assert self.s[a:a+len(w)]==w
                h=lcp(prev,w)
                for z in range(h+1,len(w)+1):
                    half=w[:z];word=half[p:][::-1]+half
                    assert self.s[a-z+p:a+z]==word
                    assert word not in have;have.add(word);freq[len(word)]+=1;order.append((p,half))
                prev=w
        assert have==target,(old,self.s,op,pos,target-have)
        assert freq==Counter(map(len,target)) and order==sorted(order)
if __name__=='__main__':
    rng=Random(20261231);total=0;maxlen=0;mxgap=0;add=dele=0
    for trial in range(32):
        t=Test(128)
        for k in range(300):
            n=len(t.s)
            if n==0:op='i'
            elif n==128:op=rng.choice('dr')
            elif k<100:op=rng.choice('iiiiir')
            else:op=rng.choice('idr')
            pos=rng.randrange(n+1 if op=='i' else n)
            # Unary and periodic phases mixed with ternary edits to exercise long APs.
            c='a' if trial%4==0 else ('ab'[pos%2] if trial%4==1 else rng.choice('abc'))
            t.edit(op,pos,c);total+=1;maxlen=max(maxlen,len(t.s))
        mxgap=max(mxgap,t.maxPerScale);add+=t.added;dele+=t.deleted
    print('PASS random scale edits',total,'max length',maxlen,'max affected gap IDs per scale',mxgap,'records added',add,'deleted',dele)
