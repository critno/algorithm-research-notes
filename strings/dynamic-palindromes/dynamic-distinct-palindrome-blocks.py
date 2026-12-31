"""Correctness-only shared persistent rope test, including block copies and witness offsets.
Explicit words/LCE scans stand in for exact PILLAR and full-string handle order.
"""
import importlib.util
from pathlib import Path
from bisect import bisect_left,insort
from collections import Counter
from random import Random
spec=importlib.util.spec_from_file_location('local_pal_test',Path(__file__).with_name('dynamic-distinct-palindrome-test.py'))
mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
representatives,pal,lcp=mod.representatives,mod.pal,mod.lcp
class Node:
    nextid=0
    def __init__(self,l=None,r=None,char=None):
        self.l=l;self.r=r;self.char=char;self.id=Node.nextid;Node.nextid+=1
        self.s=char if char is not None else l.s+r.s
        self.n=len(self.s);self.h=0 if char is not None else 1+max(l.h,r.h)
    @property
    def leaf(self):return self.char is not None

def make(a,b):return a if b is None else b if a is None else Node(a,b)
def balance(a,b):
    if a is None or b is None:return make(a,b)
    if a.h>b.h+1:
        assert not a.leaf
        if a.l.h>=a.r.h:return make(a.l,make(a.r,b))
        return make(make(a.l,a.r.l),make(a.r.r,b))
    if b.h>a.h+1:
        assert not b.leaf
        if b.r.h>=b.l.h:return make(make(a,b.l),b.r)
        return make(make(a,b.l.l),make(b.l.r,b.r))
    return make(a,b)
def join(a,b):
    if a is None or b is None:return make(a,b)
    if a.h>b.h+1:return balance(a.l,join(a.r,b))
    if b.h>a.h+1:return balance(join(a,b.l),b.r)
    return make(a,b)
def split(v,i):
    if v is None:assert i==0;return None,None
    if i==0:return None,v
    if i==v.n:return v,None
    assert not v.leaf
    if i<v.l.n:
        a,b=split(v.l,i);return a,join(b,v.r)
    a,b=split(v.r,i-v.l.n);return join(v.l,a),b
def build(s):
    if not s:return None
    if len(s)==1:return Node(char=s)
    k=len(s)//2;return make(build(s[:k]),build(s[k:]))
def extract(v,l,r):
    _,q=split(v,l);p,_=split(q,r-l);return p

def reps(v):
    if v.leaf:return [(1,0,1)]
    return [((r-l+1)%2,(l+r+1)//2,r-(l+r+1)//2+1) for l,r in representatives(v.s,v.l.n-1)]
class Test:
    def __init__(self):
        self.root=None;self.parents={};self.reps={};self.keys=[];self.dead=set();self.activations=0;self.retirements=0;self.maxshared=0
    def key(self,v,j,d):
        parity,st,length=d;return parity,v.s[st:st+length],v.id,j
    def attach(self,v,edge):
        if v is None:return
        if v in self.parents:
            assert edge not in self.parents[v];self.parents[v].add(edge);return
        assert v.id not in self.dead
        self.parents[v]={edge};self.activations+=1
        ds=reps(v);self.reps[v]=ds
        for j,d in enumerate(ds):insort(self.keys,self.key(v,j,d))
        if not v.leaf:self.attach(v.l,(v,0));self.attach(v.r,(v,1))
    def detach(self,v,edge):
        if v is None:return
        self.parents[v].remove(edge)
        if self.parents[v]:return
        del self.parents[v];self.retirements+=1;self.dead.add(v.id)
        for j,d in enumerate(self.reps.pop(v)):
            k=self.key(v,j,d);i=bisect_left(self.keys,k);assert self.keys[i]==k;self.keys.pop(i)
        if not v.leaf:self.detach(v.l,(v,0));self.detach(v.r,(v,1))
    def offset(self,v):
        ans=0;steps=0
        while v is not self.root:
            e=next(iter(self.parents[v]));assert e[0] is not None
            p,side=e;assert (p.r if side else p.l) is v
            if side:ans+=p.l.n
            v=p;steps+=1
            assert steps<=self.root.h
        return ans
    def swap(self,new):
        old=self.root
        if new is old:return
        # An immutable new root may already be a live descendant of old root.
        # Root-edge IDs differ during atomic transition; stabilize after old detached.
        self.attach(new,(None,1));self.detach(old,(None,0));self.root=new
        if new is not None:
            self.parents[new].remove((None,1));self.parents[new].add((None,0))
        self.verify()
    def verify(self):
        s=self.root.s if self.root else ''
        reachable=set();todo=[self.root] if self.root else []
        while todo:
            v=todo.pop()
            if v in reachable:continue
            reachable.add(v)
            if not v.leaf:
                assert abs(v.l.h-v.r.h)<=1;todo.extend((v.l,v.r))
        assert reachable==set(self.parents)==set(self.reps)
        self.maxshared=max(self.maxshared,sum(len(p)>1 for p in self.parents.values()))
        byid={v.id:v for v in reachable}
        assert len(reachable)<=max(0,2*len(s)-1)
        target={s[l:r+1] for l in range(len(s)) for r in range(l,len(s)) if pal(s[l:r+1])}
        have=set();freq=Counter();ordered=[]
        for parity in (0,1):
            prev=''
            for p,w,vid,j in self.keys:
                if p!=parity:continue
                v=byid[vid];_,st,length=self.reps[v][j];offset=self.offset(v)
                h=lcp(prev,w)
                for z in range(h+1,len(w)+1):
                    half=w[:z];word=half[p:][::-1]+half
                    assert word not in have;have.add(word);freq[len(word)]+=1;ordered.append((p,half))
                    l=offset+st-z+p;r=offset+st+z
                    assert s[l:r]==word,(s,l,r,word,v.s,offset)
                prev=w
        assert target==have
        assert freq==Counter(map(len,target)) and ordered==sorted(ordered)
    def insert(self,i,s):
        left,right=split(self.root,i);self.swap(join(join(left,build(s)),right))
    def copy(self,l,r,i):
        q=extract(self.root,l,r);left,right=split(self.root,i);self.swap(join(join(left,q),right))
    def cut(self,l,r,i):
        left,x=split(self.root,l);q,right=split(x,r-l);other=join(left,right);a,b=split(other,i);self.swap(join(join(a,q),b))
    def delete(self,l,r):
        left,x=split(self.root,l);_,right=split(x,r-l);self.swap(join(left,right))
if __name__=='__main__':
    rng=Random(20261231);total=0;shared=0;act=dead=0;ops=Counter();lengthmax=0
    for trial in range(30):
        t=Test();t.insert(0,'abcba'*3)
        for k in range(150):
            n=t.root.n if t.root else 0
            if n==0:op='insert'
            elif n>80:op=rng.choice(('cut','delete'))
            else:op=rng.choice(('insert','copy','copy','cut','delete'))
            before=t.root.s if t.root else ''
            if op=='insert':
                i=rng.randrange(n+1);s=''.join(rng.choice('abc') for _ in range(rng.randrange(1,9)))
                t.insert(i,s);expected=before[:i]+s+before[i:]
            else:
                l=rng.randrange(n);r=rng.randrange(l+1,n+1)
                if op=='copy':
                    i=rng.randrange(n+1);t.copy(l,r,i);expected=before[:i]+before[l:r]+before[i:]
                elif op=='cut':
                    other=before[:l]+before[r:];i=rng.randrange(len(other)+1);t.cut(l,r,i);expected=other[:i]+before[l:r]+other[i:]
                else:t.delete(l,r);expected=before[:l]+before[r:]
            assert (t.root.s if t.root else '')==expected
            ops[op]+=1;total+=1;lengthmax=max(lengthmax,len(expected))
        shared=max(shared,t.maxshared);act+=t.activations;dead+=t.retirements
    print('PASS',total,dict(ops),'maxlen',lengthmax,'live DAG shared nodes max',shared,'node activations',act,'retirements',dead)
