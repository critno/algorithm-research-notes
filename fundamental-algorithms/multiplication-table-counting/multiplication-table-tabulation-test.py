"""Independent exact finite histogram tests for the full-tabulation theorem.
Literal rational dyadic key index + sparse simulation of dense counter updates
on tractable point sets. Direct-scan box/lazy updates are separate references
for higher dimensional small cases. Fractions have exact comparisons.
"""
from fractions import Fraction
from bisect import bisect_left,bisect_right
from collections import Counter,defaultdict
from itertools import product,combinations_with_replacement
from math import prod
from random import Random
from pathlib import Path
import importlib.util
spec=importlib.util.spec_from_file_location("dyadic",Path(__file__).with_name("multiplication-table-dyadic-test.py"))
dyadic=importlib.util.module_from_spec(spec)
spec.loader.exec_module(dyadic)

def brute(n):
    result=[0]*(n+1)
    seen={}
    for a in range(1,n+1):
        for b in range(1,a+1):
            x=a*b
            if x not in seen:seen[x]=a; result[a]+=1
    return result,seen

def wfactor(fs):
    x=prod(fs)
    return min(max(d,x//d) for d in dyadic.divisors(fs))

def ceildiv(a,b): return (a+b-1)//b

def subset_products(fs):
    a=[1]*(1<<len(fs))
    for A in range(1,len(a)):
        b=A & -A
        a[A]=a[A^b]*fs[b.bit_length()-1]
    return tuple(a)

class Stats(Counter):
    pass

def tail_hist(n,Y,stats):
    ps,pi=dyadic.primes_upto(n)
    hist=[0]*(n+1)
    diff=[None]+[[0]*(pi[n//s]+2) for s in range(1,n+1)]
    accepted={}
    P=2
    def validate(m,fs,lo,hi,v,s,d1,d2):
        # Every prime handled by a single interval, and its actual minimal
        # maximum is independently found from all divisors of p*m.
        for p in ps[pi[lo-1]:pi[hi]]:
            x=p*m
            w=s*p if s else v
            assert p>=max(fs,default=1) and p>Y
            assert x not in accepted and w<=n
            assert w==wfactor(tuple(sorted(fs+(p,))))
            accepted[x]=w
            stats["tail accepted"]+=1
            stats["tail repeated"]+=bool(fs and p==fs[-1])
            stats["tail boundary square"]+=bool(p*m==d1*d1)
            stats["tail equality breakpoint"]+=bool(s and s*p==d2 and d2 is not None)
    def linear(m,fs,lo,hi,s,d1,d2):
        if lo>hi:return
        L,R=pi[lo-1]+1,pi[hi]
        if L>R:return
        assert s*hi<=n or ps[R-1]*s<=n
        diff[s][L]+=1
        diff[s][R+1]-=1
        stats["nonempty linear updates"]+=1
        validate(m,fs,lo,hi,None,s,d1,d2)
    def constant(m,fs,lo,hi,v,d1,d2):
        if lo>hi or v>n:return
        c=pi[hi]-pi[lo-1]
        if c:
            hist[v]+=c
            stats["nonempty constant updates"]+=1
            validate(m,fs,lo,hi,v,0,d1,d2)
    while P<=n:
        a=max(P,Y+1)
        y=min(n,2*P-1)
        if a<=y:
            for m,fs in dyadic.smooth(n*n//a,y,ps):
                lo=max(a,fs[-1] if fs else 1)
                if lo>y:continue
                ds=sorted(dyadic.divisors(fs))
                stats["tail cofactors"]+=1
                for i,d in enumerate(ds):
                    if i==len(ds)-1:
                        linear(m,fs,max(lo,m),y,1,d,None)
                    else:
                        e=ds[i+1]
                        s=m//d
                        l=max(lo,ceildiv(d*d,m))
                        r=min(y,ceildiv(e*e,m)-1)
                        if l>r:continue
                        linear(m,fs,l,min(r,e//s,n//s),s,d,e)
                        constant(m,fs,max(l,e//s+1),r,e,d,e)
        P*=2
    for s in range(1,n+1):
        c=0
        for j,p in enumerate(ps[:pi[n//s]],1):
            c+=diff[s][j]
            assert c>=0
            hist[s*p]+=c
        assert c+diff[s][pi[n//s]+1]==0
    direct=[0]*(n+1)
    for w in accepted.values():direct[w]+=1
    assert hist==direct
    return hist,accepted

class Index:
    def __init__(self,tuples,k,use_keys):
        self.tuples=tuples
        self.k=k
        self.use_keys=use_keys
        self.patterns=list(product((-1,0,1),repeat=k))
        self.pattern_id={z:j for j,z in enumerate(self.patterns)}
        self.D=len(self.patterns)
        self.zs=[subset_products(t) for t in tuples]
        self.ratios=[tuple(Fraction(prod(p for p,e in zip(t,s) if e==1),
                                     prod(p for p,e in zip(t,s) if e==-1)) for s in self.patterns)
                     for t in tuples]
        self.coords=[sorted(set(p[j] for p in self.ratios)) for j in range(self.D)]
        self.points=[tuple(bisect_left(c,v) for c,v in zip(self.coords,p)) for p in self.ratios]
        # Independent finite reference: a bit mask for each coordinate rank,
        # with prefix union; arbitrary-rank box membership is intersection.
        self.prefix=[]
        self.allmask=(1<<len(self.points))-1
        for j,c in enumerate(self.coords):
            masks=[0]*len(c)
            for i,pt in enumerate(self.points):masks[pt[j]]|=1<<i
            prefix=[0]
            for mask in masks:prefix.append(prefix[-1]|mask)
            self.prefix.append(prefix)
        self.queries=0
        self.coord_of_pair={}
        for A in range(1<<k):
            for B in range(1<<k):
                pat=tuple(((A>>i)&1)-((B>>i)&1) for i in range(k))
                self.coord_of_pair[A,B]=self.pattern_id[pat]
        if use_keys:
            self.R=1<<(len(tuples)-1).bit_length()
            counts=Counter()
            pt_keys=[]
            for p in self.points:
                lists=[]
                for rank in p:
                    d=self.R+rank
                    anc=[]
                    while d:
                        anc.append(d); d//=2
                    lists.append(anc)
                keys=list(product(*lists))
                pt_keys.append(keys)
                counts.update(keys)
            self.keys=sorted(counts)
            self.values=[counts[j] for j in self.keys]
            ids={key:i for i,key in enumerate(self.keys)}
            self.ancestors=[tuple(ids[key] for key in ks) for ks in pt_keys]
            self.ancsets=[set(a) for a in self.ancestors]
            self.build_records=sum(counts.values())
    def mask(self,box):
        mask=self.allmask
        for pref,(lo,hi) in zip(self.prefix,box):
            if lo>hi:return 0
            mask &= pref[hi+1]^pref[lo]
            if not mask:break
        return mask
    def indices(self,box):
        out=[]
        mask=self.mask(box)
        while mask:
            b=mask & -mask
            out.append(b.bit_length()-1)
            mask-=b
        return tuple(out)
    def nodes(self,l,r):
        l+=self.R;r+=self.R
        out=[]
        while l<r:
            if l&1:out.append(l);l+=1
            if r&1:r-=1;out.append(r)
            l//=2;r//=2
        return out
    def key_ids(self,box):
        out=[]
        for key in product(*(self.nodes(l,r+1) for l,r in box)):
            j=bisect_left(self.keys,key)
            if j<len(self.keys) and self.keys[j]==key:out.append(j)
        return tuple(out)
    def count(self,box):
        self.queries+=1
        direct=self.mask(box).bit_count()
        if not self.use_keys:return direct
        ids=self.key_ids(box)
        result=sum(self.values[i] for i in ids)
        assert result==direct
        return result

def make_index(k,Y,use_keys,cache):
    key=(k,Y,use_keys)
    if key not in cache:
        ps,_=dyadic.primes_upto(Y)
        tuples=list(combinations_with_replacement(ps,k))
        cache[key]=Index(tuples,k,use_keys) if tuples else None
    return cache[key]

class Delayed:
    def __init__(self,idx,n,stats):
        self.idx=idx
        self.n=n
        self.stats=stats
        # Sparse simulation of C[d,A,key] entries; all other dense entries
        # would be zero. For direct-reference mode use lazy ordinary boxes.
        self.rows=defaultdict(Counter) if idx.use_keys else defaultdict(list)
        self.accepted={}
    def add(self,d,A,box,products):
        assert d<=self.n
        idx=self.idx
        if idx.use_keys:
            ids=idx.key_ids(box)
            assert sum(idx.values[j] for j in ids)==len(products)
            for j in ids:
                self.rows[d,A][j]+=1
                self.stats["observed-key increments"]+=1
            actual_indices=set(idx.indices(box))
            # Every point has exactly one updated ancestor box iff in leaf.
            target=set(ids)
            for i,anc in enumerate(idx.ancsets):
                assert len(anc & target)==(1 if i in actual_indices else 0)
        else:
            self.rows[d,A].append(tuple(box))
            self.stats["scan lazy boxes"]+=1
        for x,w in products:
            assert x not in self.accepted
            self.accepted[x]=w
    def sweep(self):
        idx=self.idx
        hist=[0]*(self.n+1)
        # Sweep active (d,A) rows only; all other dense rows are zero.
        for (d,A),row in self.rows.items():
            for i,p in enumerate(idx.points):
                v=d*idx.zs[i][A]
                if idx.use_keys:
                    weight=sum(row[j] for j in idx.ancestors[i])
                else:
                    weight=sum(all(a<=x<=b for x,(a,b) in zip(p,box)) for box in row)
                if weight:assert v<=self.n
                if v<=self.n:hist[v]+=weight
                self.stats["row-point sweep visits"]+=1
        direct=[0]*(self.n+1)
        for v in self.accepted.values():direct[v]+=1
        assert hist==direct
        return hist

def classify(n,k,P,y,m,fs,idx,delayed,stats):
    ds=sorted(dyadic.divisors(fs))
    tau=len(ds)
    if max(P,fs[-1] if fs else 1)>y:return
    T=sorted({Fraction(e,d) for d in ds for e in ds}|{Fraction(n,d) for d in ds})
    Ti={v:i for i,v in enumerate(T)}
    piv={(d,e):Ti[Fraction(e,d)] for d in ds for e in ds}
    point_truth=[tuple(bisect_left(T,r) for r in pt) for pt in idx.ratios]
    labs=[]
    for co in idx.coords:
        ints=[]
        prev=0
        for j,v in enumerate(T):
            r=bisect_right(co,v)
            if r>prev:ints.append((prev,r-1,j))
            prev=r
        if prev<len(co):ints.append((prev,len(co)-1,len(T)))
        labs.append(ints)
    box=[(0,len(co)-1) for co in idx.coords]
    mi=idx.coord_of_pair[1,0]
    pco=idx.coords[mi]
    box[mi]=(bisect_left(pco,max(P,fs[-1] if fs else 1)),bisect_right(pco,y)-1)
    if box[mi][0]>box[mi][1]:return
    labels=[0]*idx.D
    full=(1<<k)-1
    visited=[0]*(idx.D+1)
    seen=set()
    def le(A,d,B,e):
        return labels[idx.coord_of_pair[A,B]]<=piv[d,e]
    def winner():
        best=None;second=False;ties=0
        for A in range(1<<k):
            for d in ds:
                C=full^A
                e=m//d
                if le(C,e,A,d):cand=(A,d);s2=False
                else:cand=(C,e);s2=True
                if best is None or le(*cand,*best) and not le(*best,*cand):
                    best=cand;second=s2
                elif le(*cand,*best) and le(*best,*cand):ties+=1
        return best,second,ties
    def dfs(j,c):
        visited[j]+=1;stats["ratio boxes"]+=1
        if j==idx.D:
            stats["ratio leaves"]+=1
            best,second,ties=winner()
            A,d=best
            accept=labels[idx.coord_of_pair[A,0]]<=Ti[Fraction(n,d)]
            ids=idx.indices(box)
            assert len(ids)==c
            assert not seen.intersection(ids)
            seen.update(ids)
            products=[]
            for i in ids:
                assert tuple(labels)==point_truth[i]
                # independent exact w(x) by all divisors of complete factors
                x=m*idx.zs[i][-1]
                v=d*idx.zs[i][A]
                assert v==wfactor(tuple(sorted(fs+idx.tuples[i])))
                assert accept==(v<=n)
                if accept:
                    products.append((x,v))
                    stats["small accepted"]+=1
                    stats["small cross repeated"]+=bool(fs and fs[-1]==idx.tuples[i][0])
                    stats["winning complement"]+=second
                    stats["winning tie opportunities"]+=bool(ties)
            if accept:delayed.add(d,A,box,products)
            return
        old=box[j]
        for lo,hi,lab in labs[j]:
            a=max(old[0],lo);b=min(old[1],hi)
            if a>b:continue
            box[j]=(a,b)
            stats["ratio split attempts"]+=1
            q=idx.count(box)
            if q:
                labels[j]=lab
                dfs(j+1,q)
        box[j]=old
    initial=set(idx.indices(box))
    c=idx.count(box)
    assert c==len(initial)
    if c:
        stats["small cofactors"]+=1
        dfs(0,c)
    assert seen==initial
    assert max(visited)<=(idx.D*len(T)+1)**k

def solve(n,Y,k,use_keys,cache,stats):
    hist,seen=tail_hist(n,Y,stats)
    ps,_=dyadic.primes_upto(Y)
    for l in range(k):
        for fs in combinations_with_replacement(ps,l):
            x=prod(fs)
            w=wfactor(fs)
            if w<=n:
                assert x not in seen
                seen[x]=w
                hist[w]+=1
                stats["short accepted"]+=1
    idx=make_index(k,Y,use_keys,cache)
    if idx:
        d=Delayed(idx,n,stats)
        q0=idx.queries
        P=2
        while P<=Y:
            y=min(Y,2*P-1)
            X=n*n//(P**k)
            if X:
                for m,fs in dyadic.smooth(X,y,ps):
                    classify(n,k,P,y,m,fs,idx,d,stats)
            P*=2
        h=d.sweep()
        assert not seen.keys()&d.accepted.keys()
        seen.update(d.accepted)
        hist=[a+b for a,b in zip(hist,h)]
        if use_keys:stats["literal rational-index queries"]+=idx.queries-q0
    return hist,seen

def main():
    rng=Random(20261231)
    stats=Stats();cache={}
    tail_cases=0
    for n in range(1,81):
        hist,seen=brute(n)
        for Y in sorted(set([1,min(n,2),max(1,n//3),n])):
            h,s=tail_hist(n,Y,stats)
            # independently select table products by greatest prime
            ps,_=dyadic.primes_upto(n)
            def mx(x):
                for p in reversed(ps):
                    if x%p==0:return p
                return 1
            exp={x:w for x,w in seen.items() if mx(x)>Y}
            assert s==exp
            hh=[0]*(n+1)
            for w in exp.values():hh[w]+=1
            assert h==hh
            tail_cases+=1
    print("tail-only full histogram cases",tail_cases,flush=True)
    cases=0
    for n in range(1,19):
        exp=brute(n)
        for k in range(1,5):
            for Y in sorted(set(min(n,v) for v in ((2,3,5,7) if k<=3 else (2,3,5)))):
                use_keys=(k==1 or k==2 and Y<=3 or k>=3 and Y<=2)
                got=solve(n,Y,k,use_keys,cache,stats)
                assert got==exp
                cases+=1
    for _ in range(28):
        n=rng.randint(10,40)
        k=rng.randint(2,4)
        Y=rng.randint(2,min(n,7 if k<=3 else 5))
        use_keys=(k==2 and Y<=3 or k>=3 and Y<=2)
        assert solve(n,Y,k,use_keys,cache,stats)==brute(n)
        cases+=1
    print("complete multi-largest whole histogram cases",cases,flush=True)
    for key in sorted(stats):print(key,stats[key],flush=True)
    built=[idx for idx in cache.values() if idx is not None and idx.use_keys]
    print("literal rational indices built",len(built),"build records",sum(i.build_records for i in built),flush=True)
    print("PASS: all minimal table sizes by product, complete histograms, exact ratio labels, winning factors and lazy observed-key transpose.",flush=True)

if __name__=="__main__": main()
