"""Verify simultaneous threshold/length rectangular deltas and O(N) sparse differences."""
from collections import Counter
from bisect import bisect_left
from pathlib import Path
import importlib.util
from random import Random
spec=importlib.util.spec_from_file_location('batch',Path(__file__).with_name('variable-palindrome-threshold-batch-test.py'))
base=importlib.util.module_from_spec(spec);spec.loader.exec_module(base)

def addrect(D,ka,kb,la,lb,delta):
    if ka>kb or la>lb:return
    for k,l,z in ((ka,la,delta),(kb+1,la,-delta),(ka,lb+1,-delta),(kb+1,lb+1,delta)):
        D[k,l]+=z
        if not D[k,l]:del D[k,l]

def compact_diff(keys,K):
    diffs=[Counter(),Counter()]
    for parity in (0,1):
        ws=[w for p,w,c in keys if p==parity];root=[0,0,[]];stack=[root];prev=''
        for w in ws:
            h=base.f.lcp(prev,w)
            while stack[-1][0]>h:stack.pop()
            if stack[-1][0]<h:
                parent=stack[-1];old=parent[2].pop();assert parent[0]<h<old[0]
                mid=[h,0,[old]];parent[2].append(mid);stack.append(mid)
            if stack[-1][0]==len(w):stack[-1][1]+=1
            else:
                leaf=[len(w),1,[]];stack[-1][2].append(leaf);stack.append(leaf)
            prev=w
        def visit(v):
            n=v[1]
            for w in v[2]:
                cnt=visit(w);addrect(diffs[parity],1,min(K,cnt),v[0]+1,w[0],1);n+=cnt
            return n
        visit(root)
    return diffs

class Batch2D(base.Batch):
    def __init__(self,K):super().__init__(K);self.D=[Counter(),Counter()];self.max_sparse=0;self.rectangles=0
    def update(self,keys,add):
        if not keys:return
        assert len(set(keys))==len(keys)
        p,W,_=max(keys,key=lambda k:len(k[1]));assert all(k[0]==p and W.startswith(k[1]) for k in keys)
        self.batches+=1;self.keys_changed+=len(keys);self.max_batch=max(self.max_batch,len(keys))
        if not add:
            for k in keys:
                i=bisect_left(self.keys,k);assert self.keys[i]==k;self.keys.pop(i)
        i=bisect_left(self.keys,(p,W,(-1,)));l=i-1;r=i;top=[]
        for _ in range(self.K):
            a=base.f.lcp(W,self.keys[l][1]) if l>=0 and self.keys[l][0]==p else 0
            b=base.f.lcp(W,self.keys[r][1]) if r<len(self.keys) and self.keys[r][0]==p else 0
            if a>=b:
                top.append(a)
                if l>=0 and self.keys[l][0]==p:l-=1
            else:top.append(b);r+=1
        top.sort();lengths=sorted(len(k[1]) for k in keys)
        points=sorted({1,len(W)+1}|{u+1 for u in top if u<len(W)}|{u+1 for u in lengths if u<len(W)})
        delta=[0]*(self.K+2);sign=1 if add else -1
        for a,b in zip(points,points[1:]):
            old=len(top)-bisect_left(top,a);new=len(lengths)-bisect_left(lengths,a);lo=old+1;hi=min(self.K,old+new)
            if lo<=hi:
                delta[lo]+=(b-a)*sign;delta[hi+1]-=(b-a)*sign
                addrect(self.D[p],lo,hi,a,b-1,sign);self.rectangles+=1
        self.breakpoints+=len(points)-1;z=0
        for k in range(1,self.K+1):z+=delta[k];self.totals[k]+=z
        if add:
            for k in keys:
                i=bisect_left(self.keys,k);assert i==len(self.keys) or self.keys[i]!=k;self.keys.insert(i,k)
        assert self.recompute()==self.totals
        assert sum(len(D) for D in self.D)<=8*len(self.keys)
        self.max_sparse=max(self.max_sparse,sum(len(D) for D in self.D))
    def check(self,s):
        assert self.D==compact_diff(self.keys,self.K)
        ds=Counter(s[l:r+1] for l in range(len(s)) for r in range(l,len(s)) if base.f.pal(s[l:r+1]))
        def prefix(k,p,L):
            if L<=0:return 0
            return sum((L-y+1)*z for (x,y),z in self.D[p].items() if x<=k and y<=L)
        def query(k,a,b):
            ans=0
            for p in (0,1):
                lo=max(1,(a+p+1)//2);hi=(b+p)//2
                if lo<=hi:ans+=prefix(k,p,hi)-prefix(k,p,lo-1)
            return ans
        for k in (1,self.K,max(1,self.K//2)):
            assert query(k,1,len(s))==self.totals[k]
            for a,b in ((1,1),(2,3),(3,9),(2,len(s)),(len(s),len(s)),(8,32)):
                assert query(k,a,b)==sum(a<=len(w)<=b and n>=k for w,n in ds.items())

if __name__=='__main__':
    rng=Random(271828);edits=rectangles=0;mx=0
    for trial in range(9):
        t=base.Test(80,(4,8,16)[trial%3]);t.tree=Batch2D(t.K)
        for j in range(120):
            n=len(t.s)
            if n==0:op='i'
            elif n>=80:op=rng.choice('dr')
            elif j<55:op=rng.choice('iiiir')
            else:op=rng.choice('idr')
            p=rng.randrange(n+1 if op=='i' else n);c='a' if trial%3==0 else ('ab'[p%2] if trial%3==1 else rng.choice('abc'))
            t.edit(op,p,c);t.tree.check(t.s);edits+=1
        rectangles+=t.tree.rectangles;mx=max(mx,t.tree.max_sparse)
    print('PASS sparse threshold-length difference',edits,'edits',rectangles,'rectangle updates; max nonzero corners',mx)
