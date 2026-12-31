"""Finite exact tests of the multi-prime decomposition and partition.
A literal sorted dyadic-key index is exercised on tractable point sets;
other cases use direct count scans as an independent reference, not as the
claimed asymptotic index. The growing-k bound is analytical, not benchmarked.
"""
from bisect import bisect_left,bisect_right
from collections import Counter
from itertools import product,combinations_with_replacement
from math import prod
from random import Random
import importlib.util
from pathlib import Path
spec=importlib.util.spec_from_file_location("dyadic",Path(__file__).with_name("multiplication-table-dyadic-test.py"))
dyadic=importlib.util.module_from_spec(spec)
spec.loader.exec_module(dyadic)

def subset_products(fs):
    v=[1]*(1<<len(fs))
    for mask in range(1,len(v)):
        bit=mask & -mask
        v[mask]=v[mask^bit]*fs[bit.bit_length()-1]
    return tuple(v)

def tuples_for(n,k,Y):
    ps,_=dyadic.primes_upto(Y)
    fs=list(combinations_with_replacement(ps,k))
    pts=[subset_products(p) for p in fs]
    return fs,pts

class Scan:
    def __init__(self,points):
        self.points=points
        self.queries=0
    def count(self,bounds):
        self.queries+=1
        return len(self.indices(bounds))
    def indices(self,bounds):
        return [i for i,p in enumerate(self.points) if all(a<=v<=b for v,(a,b) in zip(p,bounds))]

class Index:
    def __init__(self,points):
        self.points=points
        self.scan=Scan(points)
        self.queries=0
        self.D=len(points[0])
        self.R=1<<(len(points)-1).bit_length()
        self.coords=[sorted(set(p[j] for p in points)) for j in range(self.D)]
        counts=Counter()
        self.records=0
        for p in points:
            lists=[]
            for v,co in zip(p,self.coords):
                t=self.R+bisect_left(co,v)
                anc=[]
                while t:
                    anc.append(t)
                    t//=2
                lists.append(anc)
            for key in product(*lists):
                counts[key]+=1
                self.records+=1
        # explicit deterministic sorted-key queries in the test too.
        self.keys=sorted(counts)
        self.vals=[counts[key] for key in self.keys]
    def nodes(self,l,r):
        # half-open rank interval [l,r)
        l+=self.R
        r+=self.R
        ans=[]
        while l<r:
            if l&1: ans.append(l); l+=1
            if r&1: r-=1; ans.append(r)
            l//=2; r//=2
        return ans
    def indices(self,bounds):
        return self.scan.indices(bounds)
    def count(self,bounds):
        self.queries+=1
        lists=[]
        for co,(a,b) in zip(self.coords,bounds):
            l=bisect_left(co,a)
            r=bisect_right(co,b)
            if l>=r:
                assert self.scan.count(bounds)==0
                return 0
            lists.append(self.nodes(l,r))
        total=0
        for key in product(*lists):
            i=bisect_left(self.keys,key)
            if i<len(self.keys) and self.keys[i]==key:total+=self.vals[i]
        assert total==self.scan.count(bounds)
        return total

class Stats:
    def __init__(self):
        self.records=self.visited=self.attempts=self.leaves=self.accepted=self.crossrepeat=self.tuplerepeat=0
        self.indexqueries=0
    def accum(self,other):
        for k,v in vars(other).items():setattr(self,k,getattr(self,k)+v)

def classify(n,k,Y,P,y,m,fs,index,tuples,stats):
    ds=sorted(dyadic.divisors(fs))
    tau=len(ds)
    assert ds[0]==1 and ds[-1]==m and len(set(ds))==tau
    D=1<<k
    maxv=Y**k
    intervals=[]
    for j,d in enumerate(ds):
        lo=n//ds[j+1]+1 if j+1<tau else 1
        hi=n//d
        if lo<=hi: intervals.append((lo,hi,d))
    intervals.append((n+1,maxv,0))
    # Check labels independently at every possible actual coordinate value
    # for a handful of small m (unrounded exact d*a comparison).
    if m<20:
        for a in range(1,min(maxv,2*n+5)+1):
            labs=[d for lo,hi,d in intervals if lo<=a<=hi]
            assert len(labs)==1
            assert labs[0]==max((d for d in ds if d*a<=n),default=0)
    bounds=[(1,maxv)]*D
    bounds[1]=(max(P,fs[-1] if fs else 1),y)
    if bounds[1][0]>y:return set()
    labels=[0]*D
    layers=[0]*(D+1)
    got=set()
    slots=set()
    def dfs(at,c):
        layers[at]+=1
        stats.visited+=1
        if at==D:
            stats.leaves+=1
            ok=any(labels[A] and labels[(D-1)^A] and labels[(D-1)^A]>=m//labels[A] for A in range(D))
            ids=index.indices(bounds)
            assert len(ids)==c
            assert not slots.intersection(ids)
            slots.update(ids)
            # Every point in a leaf has the identical label vector.
            for i in ids:
                pt=index.points[i]
                true=tuple(max((d for d in ds if d*a<=n),default=0) for a in pt)
                assert tuple(labels)==true
                # Independent membership check by factors of x.
                fx=tuple(sorted(fs+tuples[i]))
                x=m*pt[-1]
                exp=any(d<=n and x//d<=n for d in dyadic.divisors(fx))
                assert ok==exp
                if ok:
                    assert x not in got
                    got.add(x)
                    stats.accepted+=1
                    stats.crossrepeat+=bool(fs and fs[-1]==tuples[i][0])
                    stats.tuplerepeat+=len(set(tuples[i]))<k
            return
        old=bounds[at]
        for low,high,d in intervals:
            a=max(low,old[0])
            b=min(high,old[1])
            if a>b:continue
            bounds[at]=(a,b)
            stats.attempts+=1
            v=index.count(bounds)
            if v:
                labels[at]=d
                dfs(at+1,v)
        bounds[at]=old
    stats.records+=1
    initial=index.indices(bounds)
    c=index.count(bounds)
    assert c==len(initial)
    if c:dfs(0,c)
    assert slots==set(initial)
    # Check each level against the exact theoretical arrangement bound,
    # which is only an upper bound, and ensure disjoint leaf count.
    assert max(layers)<=(D*tau+1)**k
    return got

def solve(n,k,Y,use_index,cache):
    assert 1<=Y<=n
    ps,_=dyadic.primes_upto(Y)
    stats=Stats()
    tail,got,_=dyadic.dyadic(n,lo_prime=Y+1)
    assert tail==len(got)
    for j in range(k):
        for fs in combinations_with_replacement(ps,j):
            x=prod(fs)
            z=subset_products(fs)
            if any(a<=n and x//a<=n for a in z):
                assert x not in got
                got.add(x)
    key=(k,Y,use_index)
    if key not in cache:
        tuples,points=tuples_for(n,k,Y)
        cache[key]=(tuples,(Index(points) if use_index and points else Scan(points)))
    tuples,index=cache[key]
    initial_queries=index.queries
    if tuples:
        P=2
        while P<=Y:
            y=min(Y,2*P-1)
            X=n*n//(P**k)
            if X:
                for m,fs in dyadic.smooth(X,y,ps):
                    cur=classify(n,k,Y,P,y,m,fs,index,tuples,stats)
                    assert not got.intersection(cur)
                    got.update(cur)
            P*=2
    stats.indexqueries=(index.queries-initial_queries) if use_index else 0
    return got,stats

def main():
    rng=Random(20261231)
    cache={}
    total=Stats()
    cases=0
    for n in range(1,29):
        exact=dyadic.brute(n)
        for k in range(1,5):
            for Y in sorted(set(min(n,z) for z in [2,3,5,9,max(1,n//2)])):
                # exercise literal index on low-cost deterministic cases
                use_index = (k==1 or k==2 and Y<=7 or k==3 and Y<=3)
                got,s=solve(n,k,Y,use_index,cache)
                assert got==exact
                total.accum(s)
                cases+=1
    for _ in range(90):
        n=rng.randint(10,90);k=rng.randint(2,5);Y=rng.randint(2,min(n,11))
        use_index=(k==2 and Y<=7 or k==3 and Y<=3)
        got,s=solve(n,k,Y,use_index,cache)
        assert got==dyadic.brute(n)
        total.accum(s)
        cases+=1
    print("table cases",cases,"smooth cofactors",total.records,
          "nonempty recursion boxes",total.visited,"child attempts",total.attempts,
          "disjoint leaves",total.leaves,flush=True)
    print("accepted third-branch products",total.accepted,"repeated prime across cut",total.crossrepeat,
          "repeated prime inside tuple",total.tuplerepeat,"literal-index queries",total.indexqueries,flush=True)

    # Independent randomly chosen boxes, including empty/inverted clipped ranges.
    checks=records=0
    for k,Y in [(1,13),(2,7),(2,13),(3,3)]:
        _,pts=tuples_for(0,k,Y)
        I=Index(pts)
        records+=I.records
        for _ in range(300):
            bounds=[]
            for j in range(len(pts[0])):
                r=sorted(p[j] for p in pts)
                a=rng.choice(r)+rng.choice([-1,0,1])
                b=rng.choice(r)+rng.choice([-1,0,1])
                bounds.append((min(a,b),max(a,b)))
            I.count(bounds)
            checks+=1
    print("additional exact dyadic-key random box tests",checks,"build records",records,flush=True)
    print("PASS: all full multiplication sets, unique tuples, divisor labels, accepted leaf sets and deterministic index counts.",flush=True)

if __name__=="__main__": main()
