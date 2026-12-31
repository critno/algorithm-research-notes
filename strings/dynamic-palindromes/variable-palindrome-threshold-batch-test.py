"""Actual per-AP-family nested center-bank max replacements and simultaneous threshold batch deltas."""
from collections import Counter
from pathlib import Path
from bisect import bisect_left
from random import Random
import importlib.util
spec=importlib.util.spec_from_file_location('variable',Path(__file__).with_name('variable-palindrome-threshold-test.py'))
var=importlib.util.module_from_spec(spec);spec.loader.exec_module(var)
f=var.f

def families(s,q,p,K):
    a0=max(0,p-16*q+1);b0=min(len(s)-1,p+16*q);w=s[a0:b0+1];x=p-a0;R=w[x:];out=[]
    for L in (4*q,8*q):
        if L>len(R):continue
        P=R[:L][::-1];Y=R[:2*L-1];ls=[j+L for j in range(len(Y)-L+1) if Y[j:j+L]==P]
        def emit(c):
            l,r=f.maxpal(w,c);l+=a0;r+=a0;st=(l+r+1)//2;return ((r-l+1)%2,st,r-st+1)
        if len(ls)==1:out.append([emit(2*x+ls[0]-1)])
        elif ls:
            d=ls[1]-ls[0];assert ls==list(range(ls[0],ls[-1]+1,d));a=x;b=x+ls[-1]-1
            while a and w[a-1]==w[a+d-1]:a-=1
            while b+1<len(w) and w[b+1]==w[b+1-d]:b+=1
            for i in (0,1):
                cs=[2*x+l-1 for l in ls[i::2]];cs.sort(key=lambda c:abs(c-a-b))
                if cs:out.append([emit(c) for c in cs[:K]])
    return out

class Batch:
    def __init__(self,K):self.K=K;self.keys=[];self.totals=[0]*(K+1);self.batches=self.keys_changed=self.breakpoints=self.max_batch=0
    def recompute(self):return var.compact_hist(self.keys,self.K)
    def update(self,keys,add):
        if not keys:return
        assert len(set(keys))==len(keys)
        p,W,_=max(keys,key=lambda k:len(k[1]));assert all(k[0]==p and W.startswith(k[1]) for k in keys),(W,keys)
        self.batches+=1;self.keys_changed+=len(keys);self.max_batch=max(self.max_batch,len(keys))
        if not add:
            for k in keys:
                i=bisect_left(self.keys,k);assert self.keys[i]==k;self.keys.pop(i)
        i=bisect_left(self.keys,(p,W,(-1,)));l=i-1;r=i;top=[]
        for _ in range(self.K):
            a=f.lcp(W,self.keys[l][1]) if l>=0 and self.keys[l][0]==p else 0
            b=f.lcp(W,self.keys[r][1]) if r<len(self.keys) and self.keys[r][0]==p else 0
            if a>=b:
                top.append(a)
                if l>=0 and self.keys[l][0]==p:l-=1
            else:top.append(b);r+=1
        direct=sorted([f.lcp(W,k[1]) for k in self.keys if k[0]==p],reverse=True)+[0]*self.K
        assert top==direct[:self.K]
        top.sort();lengths=sorted(len(k[1]) for k in keys)
        points=sorted({1,len(W)+1}|{u+1 for u in top if u<len(W)}|{u+1 for u in lengths if u<len(W)})
        delta=[0]*(self.K+2)
        for a,b in zip(points,points[1:]):
            old=len(top)-bisect_left(top,a);new=len(lengths)-bisect_left(lengths,a)
            lo=old+1;hi=min(self.K,old+new)
            if lo<=hi:delta[lo]+=(b-a)*(1 if add else -1);delta[hi+1]-=(b-a)*(1 if add else -1)
        self.breakpoints+=len(points)-1
        z=0
        for k in range(1,self.K+1):z+=delta[k];self.totals[k]+=z
        if add:
            for k in keys:
                i=bisect_left(self.keys,k);assert i==len(self.keys) or self.keys[i]!=k;self.keys.insert(i,k)
        # Verify the whole simultaneous threshold vector after each nested family batch.
        assert self.recompute()==self.totals

class Test:
    def __init__(self,N,K):
        self.K=K;self.s='';self.leaves=[];self.nid=0;self.parts=[];self.records={};self.banks={};self.maxkeys={};self.tree=Batch(K);q=1
        while 8*q<=N:self.parts.append(f.Part(q));q*=2
    def change_family(self,recs,add):
        changed=set()
        for p,v,n,cent,w in recs:
            changed.add(cent)
            if add:self.banks.setdefault(cent,Counter())[w]+=1
            else:
                d=self.banks[cent];d[w]-=1
                if not d[w]:del d[w]
                if not d:del self.banks[cent]
        rem=[];ins=[]
        for c in changed:
            old=self.maxkeys.get(c);new=(c[0],max(self.banks[c],key=len),c) if c in self.banks else None
            if old==new:continue
            if old is not None:rem.append(old);self.maxkeys.pop(c)
            if new is not None:ins.append(new);self.maxkeys[c]=new
        # The key lemma tested: both rem/ins are nested chains, even when other families overlap.
        self.tree.update(rem,False);self.tree.update(ins,True)
    def drop(self,rid):
        for fam in self.records.pop(rid,[]):self.change_family(fam,False)
    def add(self,rid,fs):
        rec=[]
        for fam in fs:
            rr=[]
            for p,a,n in fam:
                v=self.leaves[a];c=(p,v) if p else (p,self.leaves[a-1],v);w=self.s[a:a+n];rr.append((p,v,n,c,w))
            assert len(set(row[3] for row in rr))==len(rr)
            rec.append(rr);self.change_family(rr,True)
        self.records[rid]=rec
    def edit(self,op,pos,c):
        old=self.s;oldL=self.leaves[:];oldg=[p.gaps() for p in self.parts]
        if op=='i':self.leaves.insert(pos,self.nid);self.s=old[:pos]+c+old[pos:];self.nid+=1
        elif op=='d':self.leaves.pop(pos);self.s=old[:pos]+old[pos+1:]
        else:self.leaves[pos]=self.nid;self.s=old[:pos]+c+old[pos+1:];self.nid+=1
        remove=[];add=[]
        for pt,og in zip(self.parts,oldg):
            q=pt.q;pt.edit(op,pos);ng=pt.gaps();ids={i for i,p in og.items() if abs(p-pos)<=32*q+2}|{i for i,p in ng.items() if abs(p-pos)<=32*q+2}
            remove.extend((q,i) for i in ids)
            add.extend(((q,i),families(self.s,q,ng[i],self.K)) for i in ids&ng.keys())
        a={leaf:i for i,leaf in enumerate(oldL)};b={leaf:i for i,leaf in enumerate(self.leaves)}
        ids={leaf for leaf,i in a.items() if abs(i-pos)<=8}|{leaf for leaf,i in b.items() if abs(i-pos)<=8}
        remove.extend((0,v) for v in ids)
        add.extend(((0,v),[[x] for x in f.short_reps(self.s,b[v])]) for v in ids&b.keys())
        # Critically: every old affected family is removed before any new family inserted.
        for rid in remove:self.drop(rid)
        for rid,fs in add:self.add(rid,fs)
        direct={}
        for group in self.records.values():
            for fam in group:
                for p,v,n,cent,w in fam:
                    a=b[v];assert self.s[a:a+n]==w and cent==((p,v) if p else (p,self.leaves[a-1],v))
                    direct.setdefault(cent,Counter())[w]+=1
        assert self.banks==direct
        assert self.tree.keys==sorted((c[0],max(d,key=len),c) for c,d in direct.items())
        want=Counter(self.s[l:r+1] for l in range(len(self.s)) for r in range(l,len(self.s)) if f.pal(self.s[l:r+1]))
        assert self.tree.totals==[0]+[sum(c>=k for c in want.values()) for k in range(1,self.K+1)]
        # Counts for arbitrary k > K only via sampled suffix queries; don't misuse small-threshold truncation.
        for k in {self.K+1,len(self.s)+1,max(1,len(self.s)//3)}:assert var.sample_count(self.s,k)==sum(c>=k for c in want.values())
if __name__=='__main__':
    rng=Random(20261231);total=0;batches=keys=breakpoints=mx=0
    for trial in range(18):
        t=Test(100,(1,2,4,8,16,24)[trial%6])
        for j in range(180):
            n=len(t.s)
            if not n:op='i'
            elif n>=100:op=rng.choice('dr')
            elif j<85:op=rng.choice('iiiiir')
            else:op=rng.choice('idr')
            pos=rng.randrange(n+1 if op=='i' else n);c='a' if trial%3==0 else ('ab'[pos%2] if trial%3==1 else rng.choice('abc'))
            t.edit(op,pos,c);total+=1
        batches+=t.tree.batches;keys+=t.tree.keys_changed;breakpoints+=t.tree.breakpoints;mx=max(mx,t.tree.max_batch)
    print('PASS nested-family batches',total,'edits',batches,'batches',keys,'center key changes',breakpoints,'length intervals',mx,'max batch size')
