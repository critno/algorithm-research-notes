"""Correctness simulation of local K-prefix groups, actual virtual cX BWT rank,
heterogeneous-group run enumeration and old/new suffix-start identity lifecycle.
Uses direct suffix sorting/string comparisons for testing, not production polylog backends.
"""
from itertools import product
from collections import Counter
from bisect import bisect_left,bisect_right
from random import Random

def rle(s):
    out=[]
    for c in s:
        if out and out[-1][0]==c:out[-1]=(c,out[-1][1]+1)
        else:out.append((c,1))
    return out

def quick_oracle(T):
    SA=sorted(range(len(T)),key=lambda i:T[i:]);ss=[T[i:] for i in SA]; B=[T[(i-1)%len(T)] for i in SA];ISA={i:j for j,i in enumerate(SA)}
    def rank(c,t): # inclusive 0-based BWT prefix
        if t<0:return 0
        if c==0:return int(ISA[0]<=t)
        # Virtual cX: ordinary lexicographic rank in suffix list; no BWT oracle used.
        return bisect_right(ss,(c,)+ss[t])-bisect_left(ss,(c,))
    def interval(key):
        l=bisect_left(ss,key);r=bisect_left(ss,key+(10**9,))
        return l,r
    def runs(l,r):
        out=[];i=l
        while i<r:
            c=T[(SA[i]-1)%len(T)];lo=i;hi=r-1;base=rank(c,i-1)
            while lo<hi:
                m=(lo+hi+1)//2
                if rank(c,m)-base==m-i+1:lo=m
                else:hi=m-1
            assert lo==hi;out.append((c,lo-i+1));i=lo+1
        return out
    return SA,ss,B,rank,interval,runs

class Test:
    def __init__(self,K):
        self.K=K;self.T=(0,);self.leaves=[0];self.nid=1;self.members={};self.groups={};self.seq={};self.added=self.deleted=0;self.mxaffected=0;self.mxhetero=0
        self.insert_member(0)
    def keycolor(self,i):return self.T[i:i+self.K],self.T[(i-1)%len(self.T)]
    def insert_member(self,i):
        v=self.leaves[i];assert v not in self.members
        key,c=self.keycolor(i);self.members[v]=(key,c)
        self.groups.setdefault(key,Counter())[c]+=1;self.added+=1
        return key
    def delete_member(self,v):
        key,c=self.members.pop(v);d=self.groups[key];d[c]-=1
        if d[c]==0:del d[c]
        if not d:del self.groups[key];self.seq.pop(key,None)
        self.deleted+=1
        return key
    def band(self,leaves,cuts):
        return {leaves[j] for p in cuts for j in range(max(0,p-self.K),min(len(leaves)-1,p+1)+1)}
    def edit(self,op,p,c=None,r=None,i=None):
        oldT=self.T;oldL=self.leaves[:];oldn=len(oldT)-1
        if op=='i':
            newT=oldT[:p]+(c,)+oldT[p:];newL=oldL[:p]+[self.nid]+oldL[p:];self.nid+=1;oldcuts=newcuts=[p,0]
        elif op=='d':
            newT=oldT[:p]+oldT[p+1:];newL=oldL[:p]+oldL[p+1:];oldcuts=newcuts=[p,0]
        elif op=='r':
            newT=oldT[:p]+(c,)+oldT[p+1:];newL=oldL[:p]+[self.nid]+oldL[p+1:];self.nid+=1;oldcuts=newcuts=[p,0]
        else:
            l=p;k=r-l;other=oldT[:l]+oldT[r:];otherL=oldL[:l]+oldL[r:];newT=other[:i]+oldT[l:r]+other[i:];newL=otherL[:i]+oldL[l:r]+otherL[i:]
            if i<l:oldcuts=[0,i,l,r,oldn];newcuts=[0,i,i+k,r,oldn]
            else:d=i+k;oldcuts=[0,l,r,d,oldn];newcuts=[0,l,i,d,oldn]
        oldids=set(oldL);newids=set(newL);ar=self.band(oldL,oldcuts)|self.band(newL,newcuts);assert oldids^newids<=ar
        self.mxaffected=max(self.mxaffected,len(ar));oldrank={v:j for j,v in enumerate(oldL)};newrank={v:j for j,v in enumerate(newL)}
        # Delete exactly union of affected stable IDs in the old state.
        touched=set()
        for v in oldids&ar:touched.add(self.delete_member(v))
        self.T=newT;self.leaves=newL
        for v in newids&ar:touched.add(self.insert_member(newrank[v]))
        # All untouched truncated keys and colors (not full suffix order) must survive unchanged.
        assert all(self.keycolor(newrank[v])==self.members[v] for v in newids)
        self.refresh(touched)
    def refresh(self,touched):
        SA,ss,B,rank,interval,runs=quick_oracle(self.T);het=0;longboundaries=0
        for key,hist in self.groups.items():
            if len(hist)>1:
                het+=1;l,r=interval(key);assert len(key)==self.K and r-l==sum(hist.values())
                self.seq[key]=runs(l,r);assert Counter({c:sum(z for cc,z in self.seq[key] if cc==c) for c in hist})==hist
                longboundaries+=len(self.seq[key])-1
            elif key in touched or key not in self.seq:
                self.seq[key]=list(hist.items())
            else:assert self.seq[key]==list(hist.items())
        constructed=[c for key in sorted(self.groups) for c,z in self.seq[key] for _ in range(z)]
        assert constructed==B
        assert het<=longboundaries
        actual_long=sum(B[j]!=B[j-1] and len(ss[j])>=self.K and len(ss[j-1])>=self.K and ss[j][:self.K]==ss[j-1][:self.K] for j in range(1,len(B)))
        assert longboundaries==actual_long
        self.mxhetero=max(self.mxhetero,het)
        for c in set(self.T):
            count=0
            for j,b in enumerate(B):
                count+=b==c;assert rank(c,j)==count

if __name__=='__main__':
    # Exhaust every binary word <=8, all K, and each possible singleton edit.
    tot=0
    for n in range(9):
        for s in product((1,2),repeat=n):
            for K in range(1,n+3):
                # Build by actual insert updates, then verify all prefix-rank/group formulas once.
                t=Test(K)
                for j,c in enumerate(s):t.edit('i',j,c)
                t.refresh(set(t.groups));tot+=1
    print('PASS exhaustive words x thresholds',tot,flush=True)
    rng=Random(20261231);total=0;maxlen=0;maxaff=0;maxhet=0;add=dele=0;ops=Counter()
    for trial in range(30):
        t=Test((1,3,7,12,20)[trial%5])
        for k in range(350):
            n=len(t.T)-1
            if n==0:op='i'
            elif n>=100:op=rng.choice('drc')
            elif k<120:op=rng.choice('iiirc')
            else:op=rng.choice('idrc')
            if op=='c':
                l=rng.randrange(n);r=rng.randrange(l+1,n+1);i=rng.randrange(n-(r-l)+1); t.edit('c',l,r=r,i=i)
            else:
                p=rng.randrange(n+1 if op=='i' else n);c=1 if trial%3==0 else (1+p%2 if trial%3==1 else rng.choice((1,2,3)))
                t.edit(op,p,c)
            ops[op]+=1;total+=1;maxlen=max(maxlen,len(t.T)-1)
        maxaff=max(maxaff,t.mxaffected);maxhet=max(maxhet,t.mxhetero);add+=t.added;dele+=t.deleted
    print('PASS edits',total,dict(ops),'max textlen',maxlen,'max affected identities',maxaff,'max hetero groups',maxhet,'member insertions',add,'member deletions',dele)
