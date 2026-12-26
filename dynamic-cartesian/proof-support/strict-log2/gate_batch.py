"""Incremental raw-gate batch skeleton for fixed dyadic positional/value trees.

The geometry oracle below deliberately scans small arrays to independently check
the classifier. Its interface only performs O(K) order-statistic searches per
insertion; replace scan_oracle.cell by O(1) geometry summaries and range_bracket
by O(K)-time Patricia searches for the target bound. No dynamic DP or temporal
encounter cache is implemented here.
"""
from collections import defaultdict
from dataclasses import dataclass
from random import Random
from math import log2
import argparse

def power(n): return 1<<max(1,(n-1).bit_length())
def uniqmax(a, seq):
    return max(seq,key=lambda i:a[i],default=None)

def val(a,i): return a[i] if i is not None else -1

@dataclass(frozen=True)
class Side:
    # Points encountered from seam outward
    ids: tuple
    lowmax: int|None
    highmax: int|None
    firsthigh: int|None
    lasthigh: int|None
    prefmax: int|None
    firstlow: int|None
@dataclass(frozen=True)
class Cell:
    p: int
    g: int
    lo: int
    mid: int
    hi: int
    focal: bool
    left: Side
    right: Side
    inside: tuple
    opposite: tuple
    z: int|None
    oppmax: int|None
    @property
    def a(self):return self.left.prefmax
    @property
    def b(self):return self.right.prefmax
    @property
    def c(self):return self.right.lowmax

class ScanOracle:
    """Slow oracle. Cell summaries are free in the abstract endpoint budget."""
    def __init__(self,a):
        self.a=a;self.searches=0
    def side(self,ids,lo,mid,hi):
        a=self.a
        low=[i for i in ids if lo<a[i]<=mid]
        high=[i for i in ids if mid<a[i]<=hi]
        pref=[]
        for i in ids:
            if mid<a[i]<=hi:break
            if lo<a[i]<=mid:pref.append(i)
        return Side(tuple(ids),uniqmax(a,low),uniqmax(a,high),
                    high[0] if high else None,high[-1] if high else None,
                    uniqmax(a,pref),low[0] if low else None)
    def cell(self,p,g,l,r,lo,mid,hi,x):
        a=self.a; focal=p in l
        own=l if focal else r
        opp=r if focal else l
        I=tuple(own[:own.index(p)])
        z=uniqmax(a,[i for i in I if 0<=a[i]<x])
        M=uniqmax(a,[i for i in opp if 0<=a[i]<x])
        return Cell(p,g,lo,mid,hi,focal,self.side(l,lo,mid,hi),
                    self.side(r,lo,mid,hi),I,tuple(opp),z,M)
    def bracket(self,ids,lo,hi,t):
        """One abstract O(K) directional first-greater + prefix-max lookup."""
        self.searches+=1
        a=self.a;prev=None
        for i in ids:
            if lo<a[i]<=hi:
                if a[i]>t:return prev,i
                if prev is None or a[i]>a[prev]:prev=i
        return prev,None

def direct_gates(o,C):
    """Slow independent full local compiler, counted as one expensive-cell call."""
    a=o.a;o.searches+=1
    l=[i for i in C.left.ids if C.lo<a[i]<=C.hi]
    r=[i for i in C.right.ids if C.lo<a[i]<=C.hi]
    if not l or not r:return {}
    D=lambda w:[i for i in w if a[i]<=C.mid]
    H=lambda w:[i for i in w if a[i]>C.mid]
    def S(w):
        z=[]
        for i in w:
            if not z or a[i]>a[z[-1]]:z.append(i)
        return z
    aa,bb=val(a,C.a),val(a,C.b);d=min(aa,bb)
    c=val(a,C.c);ch=val(a,C.right.highmax)
    ed=[i for i in S(D(l)) if a[i]<c]
    eh=[i for i in S(H(l)) if a[i]<ch]
    L=[i for i in ed if a[i]<=d]
    M=[i for i in ed if d<a[i]<=aa]
    N=[i for i in ed if aa<a[i]]
    whole=r[::-1]+l
    t=[i for i in S(D(whole)) if i not in S(whole)]
    A=[i for i in t if i in r];B=[i for i in t if i in l and a[i]<=aa]
    W=[i for i in t if i in l and a[i]>aa];P=M+B
    ans={}
    for k,u,v in [(1,L,M+N),(2,M,N),(3,A,B+W),(4,B,W),
                  (5,M,B),(6,N,W),(7,L,P),(8,L+P,eh)]:
        if u and v:ans[k]=(u[-1],v[0])
    return ans


def summarized_gates(o,C):
    """Exact local compiler using 3 directional bracket queries + summaries."""
    a=o.a
    if C.left.lowmax is None and C.left.highmax is None:return {}
    if C.right.lowmax is None and C.right.highmax is None:return {}
    aa,bb,cc=val(a,C.a),val(a,C.b),val(a,C.c)
    d=min(aa,bb)
    yd,jd=o.bracket(C.left.ids,C.lo,C.mid,d)
    ya,ja=o.bracket(C.left.ids,C.lo,C.mid,aa)
    yc,jc=o.bracket(C.left.ids,C.lo,C.mid,cc)
    # Since low records strictly increase toward the far side, these are
    # exact contiguous operand bounds (not full list construction).
    Ltail=yd
    MNhead=jd if jd is not None and a[jd]<cc else None
    Mhead=MNhead if MNhead is not None and a[MNhead]<=aa else None
    Mtail=(ya if aa<cc else yc) if Mhead is not None else None
    Nhead=ja if ja is not None and aa<cc and a[ja]<cc else None
    Ntail=yc if Nhead is not None else None
    Aend=None
    if C.c is not None and C.right.lasthigh is not None and C.right.ids.index(C.right.lasthigh)>C.right.ids.index(C.c):
        Aend=C.c
    Bhead=jc if C.right.firsthigh is not None and jc is not None and a[jc]<=aa else None
    Btail=ya if Bhead is not None else None
    Whead=(ja if aa>=cc else jc) if C.left.firsthigh is not None or C.right.firsthigh is not None else None
    Phead=Mhead if Mhead is not None else Bhead
    EHigh=C.left.firsthigh
    if EHigh is not None and a[EHigh]>=val(a,C.right.highmax):EHigh=None
    pairs=[(1,Ltail,MNhead),(2,Mtail,Nhead),
           (3,Aend,Bhead if Bhead is not None else Whead),
           (4,Btail,Whead),(5,Mtail,Bhead),
           (6,Ntail,Whead),(7,Ltail,Phead),(8,C.a,EHigh)]
    return {k:(u,v) for k,u,v in pairs if u is not None and v is not None}

def cells(o,p,x,n,univ):
    for width in (1<<i for i in range(1,n.bit_length())):
        st=p//width*width;g=st+width//2
        for vw in (1<<i for i in range(1,univ.bit_length())):
            lo=(x-1)//vw*vw;mid=lo+vw//2;hi=lo+vw
            for col in (0,1):
                l=list(range(g-1,st-1,-1));r=list(range(g,st+width))
                if col:l,r=r,l
                yield (g,lo,hi,col),o.cell(p,g,l,r,lo,mid,hi,x)

def grouped_brackets(o,reqs,x):
    """Resolve actual nested-D threshold requests with grouped searches.

    A request is (tag, subtype, cell, threshold-id, origin='fixed'|'behind').
    'fixed': opposite focal window, all relevant keys < x.
    'behind': modified focal half, no D>threshold before p; only search away
              from p, add known I_g maximum (by lower-bound filtering).
    All boxes in each group contain threshold and x.
    """
    a=o.a
    groups=defaultdict(list)
    for tag,typ,C,t,origin in reqs:
        groups[C.g,t,origin,tag[-1]].append((tag,typ,C,t,origin))
    out={}
    greater={} # (D lo,hi,direction) => first >x and preceding max
    for (_,t,origin,_),rows in groups.items():
        c0=min(rows,key=lambda r:r[2].mid-r[2].lo)[2]
        ids0=c0.left.ids
        # All cells of fixed seam have same focal window. For behind, query
        # whole physical direction from p, then filter finite windows below.
        if origin=='behind':
            step=-1 if c0.left.ids[0] > c0.p else 1
            # left.ids is seam-outward; infer direction from first and last
            if len(c0.left.ids)>1:step=1 if c0.left.ids[1]>c0.left.ids[0] else -1
            elif c0.left.ids[0]==c0.p:
                step=-1 if c0.left.ids[0]<c0.g else 1
            ids0=tuple(range(c0.p+step, len(a) if step>0 else -1,step))
        _,q0=o.bracket(ids0,c0.lo,c0.mid,a[t])
        common=q0 if q0 is not None and a[q0]<x else None
        winners=[]
        for tag,typ,C,t,origin in rows:
            q=common;pre=None
            if origin=='behind':
                key=C.lo,C.mid,step
                if key not in greater:
                    greater[key]=o.bracket(ids0,C.lo,C.mid,x)
                pref_hi,hi=greater[key]
                if hi is not None and (q is None or abs(hi-C.p)<abs(q-C.p)):
                    q=hi;pre=pref_hi
            if q is not None and min(C.left.ids[0],C.left.ids[-1])<=q<=max(C.left.ids[0],C.left.ids[-1]) and C.lo<a[q]<=C.mid:
                if q==common:
                    winners.append((tag,typ,C,q))
                else:
                    z=C.z if C.z is not None and C.lo<a[C.z]<=C.mid else None
                    pre=uniqmax(a,[i for i in (pre,z) if i is not None])
                    out[tag,typ]=(pre,q)
            else:
                out[tag,typ]=(None,None)
        if winners:
            _,_,wid,q=winners[0]
            box=min((C for _,_,C,_ in winners),key=lambda C:C.lo)
            # Prefix max to common candidate; one call on lowest lower bound.
            pref,_=o.bracket(ids0,box.lo,box.mid,a[t])
            for tag,typ,C,q in winners:
                pre=pref if pref is not None and C.lo<a[pref]<=C.mid else None
                if origin=='behind':
                    z=C.z if C.z is not None and C.lo<a[C.z]<=C.mid else None
                    pre=uniqmax(a,[i for i in (pre,z) if i is not None])
                out[tag,typ]=(pre,q)
    return out

def batch(old,new,p,x,n,univ):
    a,b=old.a,new.a
    oldcells=dict(cells(old,p,x,n,univ))
    newcells=dict(cells(new,p,x,n,univ))
    diff={};reqs=[];good={}
    for tag,C in oldcells.items():
        E=newcells[tag]
        if x<=C.mid:
            if any(x<a[i]<=C.mid for i in C.inside):continue
            exceptional=(any(C.mid<a[i]<=C.hi for i in C.inside) or
                         any(x<a[i]<=C.hi for i in C.opposite))
            if exceptional:
                diff[tag]=summarized_gates(old,C),summarized_gates(new,E);continue
            good[tag]=C
            if C.focal:
                if C.left.firsthigh is not None and C.c is not None and val(a,C.a)<a[C.c]:
                    # a=t_V>z: one per layer and direction; below collected
                    # in separate grouping since threshold differs by layer.
                    if C.a is not None:
                        if C.z is None or a[C.a]>a[C.z]:
                            reqs.append((tag,'a-layer',C,C.a,'layer'))
                        else:reqs.append((tag,'a',C,C.a,'behind'))
                    reqs.append((tag,'c',C,C.c,'behind'))
            else:
                if C.right.firsthigh is not None and C.a is not None and val(a,C.b)<a[C.a]:
                    if C.b is not None:reqs.append((tag,'b',C,C.b,'fixed'))
                    if C.c is not None and a[C.c]<x:reqs.append((tag,'c',C,C.c,'fixed'))
        else:
            first=not any(C.mid<a[i]<=C.hi for i in C.inside)
            if first:
                # Include only actual nonempty opposite side in V.
                if any(C.lo<a[i]<=C.hi for i in C.opposite):
                    diff[tag]=summarized_gates(old,C),summarized_gates(new,E)
            elif not C.focal:
                # Only gate3 and gate8 can change. Detect with cheap summary.
                c= C.c
                def anotempty(R):
                    if R.c is None or R.right.lasthigh is None:return False
                    # In outer-to-seam scan H must precede c.
                    return R.right.ids.index(R.right.lasthigh)>R.right.ids.index(R.c)
                gate3= c is not None and val(a,C.left.lowmax)>a[c] and anotempty(C)!=anotempty(E)
                y=C.left.firsthigh
                gate8=(y is not None and C.a is not None and
                       val(a,C.right.highmax)<a[y]<x and val(b,E.right.highmax)==x)
                if gate3 or gate8:diff[tag]=summarized_gates(old,C),summarized_gates(new,E)
    # For per-layer a threshold, independent of seam; query once from p
    # outward, predecessor is a itself (given). Filter window.
    br={};layers={}
    commonreq=[]
    for tag,typ,C,t,origin in reqs:
        if origin=='layer':
            step=-1 if C.p<C.g else 1 # focal half points away from seam
            key=C.lo,C.mid,t,step
            if key not in layers:
                ids=tuple(range(C.p+step,len(a) if step>0 else -1,step))
                _,q=old.bracket(ids,C.lo,C.mid,a[t]);layers[key]=q
            q=layers[key]
            br[tag,'a']=(t,q) if q is not None and min(C.left.ids[0],C.left.ids[-1])<=q<=max(C.left.ids[0],C.left.ids[-1]) else (None,None)
        else:commonreq.append((tag,typ,C,t,origin))
    br.update(grouped_brackets(old,commonreq,x))
    for tag,C in good.items():
        ans={}
        q=lambda typ:br.get((tag,typ),(None,None))
        if C.focal:
            u,v=q('a')
            if u is not None and v is not None and a[v]<val(a,C.c):ans[1]=(u,v)
            u,v=q('c')
            if u is not None and v is not None and a[u]>val(a,C.a):ans[6]=(u,v)
        else:
            y,j=q('b');u,v=q('c')
            c=val(a,C.c);bb=val(a,C.b)
            if y is not None and j is not None and a[j]<c:
                ans[1]=ans[7]=(y,j)
            if v is not None and C.c is not None and C.right.lasthigh is not None and C.right.ids.index(C.right.lasthigh)>C.right.ids.index(C.c):
                ans[3]=(C.c,v)
            if u is not None and v is not None and a[u]>bb:ans[5]=(u,v)
            if 7 not in ans and u is not None and v is not None and a[u]<=bb:ans[7]=(u,v)
        if ans:diff[tag]=ans,{}
    events={(tag,k,e,sgn) for tag,(o,n) in diff.items() for sg,sgn,m in [(o,-1,o),(n,1,n)] for k,e in m.items() if (n if sgn==-1 else o).get(k)!=e}
    return events

def exhaustive_expected(old,new,p,x,n,univ):
    out=set()
    O=dict(cells(old,p,x,n,univ));N=dict(cells(new,p,x,n,univ))
    for tag,C in O.items():
        a=direct_gates(old,C);b=direct_gates(new,N[tag])
        for k,e in a.items():
            if b.get(k)!=e:out.add((tag,k,e,-1))
        for k,e in b.items():
            if a.get(k)!=e:out.add((tag,k,e,+1))
    return out

def run(trials,seed):
    r=Random(seed);ratio=0;pair_ratio=0
    for it in range(trials):
        n=r.choice([8,16,32,64]);U=n*2
        a=r.sample(range(1,U+1),n)
        p=r.randrange(n);x=a[p];b=a[:];b[p]=-1
        old,new=ScanOracle(b),ScanOracle(a)
        got=batch(old,new,p,x,n,U)
        cost=old.searches+new.searches
        want=exhaustive_expected(ScanOracle(b),ScanOracle(a),p,x,n,U)
        if got!=want:
            print('FAIL',it,a,p,x,'missing',want-got,'extra',got-want)
            raise AssertionError
        K=n.bit_length()
        ratio=max(ratio,cost/K)
        pair_ratio=max(pair_ratio,len({(tag[-1],e) for tag,k,e,s in got})/K)
    print(f'OK {trials}, max lookup/K={ratio:.2f}, max distinct pair/K={pair_ratio:.2f}')

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--trials',type=int,default=1000);p.add_argument('--seed',type=int,default=42);q=p.parse_args(); run(q.trials,q.seed)
