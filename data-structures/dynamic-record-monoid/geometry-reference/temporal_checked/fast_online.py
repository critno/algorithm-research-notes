"""Strict online sum of running maxima on a zero-based inclusive interval.

This implementation uses the rank-free frozen-window geometry. Input heights
are compared directly; only small depth labels and position codes are packed.
"""
from dataclasses import dataclass, field
from heapq import merge
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent.parent / "temporal_overlay"))
from marked_directory import Encoding
from small_depth_rmq import DepthEncoding
from static_rmq import StaticRMQ
from physical_storage import Physical


def winner(a,b):
    if a is None: return b
    if b is None: return a
    if a[0]!=b[0]: return a if a[0]>b[0] else b
    return a if a[1]<=b[1] else b


def qualifies(item,h,reverse):
    return item is not None and (item[0]>=h if reverse else item[0]>h)


@dataclass(slots=True)
class Candidate:
    target: int
    cut: int


@dataclass(slots=True)
class Atom:
    lo: int
    hi: int
    h: object
    peak: int
    edited: bool
    successor: int = -1
    full_hit: int = -1
    forward_sources: list = field(default_factory=list)
    forward_seeds: list = field(default_factory=list)
    reverse_seeds: list = field(default_factory=list)
    candidates: list = field(default_factory=list)
    score: object = 0
    correction: object = 0


@dataclass(slots=True)
class Domain:
    lo: int
    hi: int
    target: int
    lower: int = -1
    upper: int = -1


@dataclass(slots=True,eq=False)
class DenseSite:
    p: int
    h: object = None
    priorSite: object = None
    nextSite: object = None
    childItem: object = None
    right_gap: object = None


class DensePhysical:
    """The phase root has every physical integer and needs no refined tree."""
    def __init__(self,values,routes):
        self.n=len(values); self.depth=0; self.active_child=None; self.routes=routes
        self.first=DenseSite(-1); routes[0].append(self.first)
        old=self.first
        for p,h in enumerate(values):
            site=DenseSite(p,h,old)
            old.nextSite=site; routes[p+1].append(site); old=site
        self.last=DenseSite(self.n,None,old); old.nextSite=self.last
        routes[self.n+1].append(self.last)

    def site(self,p):
        return self.routes[p+1][0]

    def known(self,p):
        return -1<=p<=self.n

    def seek(self,left,right,compare):
        # All integer candidates exist. Double from both true bounding sites
        # before bisecting the first covered subrange. A real equality is
        # always found because the caller certified an interior physical hit.
        a,b=left.p,right.p; low,high=a,b; step=1
        while a+step<b-step:
            at=a+step; item=self.site(at); side=compare(item)
            if side==0: return item,None
            if side<0: high=at; break
            low=at
            at=b-step; item=self.site(at); side=compare(item)
            if side==0: return item,None
            if side>0: low=at; break
            high=at; step*=2
        while high-low>1:
            mid=(low+high)//2; item=self.site(mid); side=compare(item)
            if side==0: return item,None
            if side>0: low=mid
            else: high=mid
        raise AssertionError("the certified dense gap has no qualifying site")

    def explicit_close(self):
        assert self.active_child is None
        item=self.first
        while item is not None:
            nxt=item.nextSite
            popped=self.routes[item.p+1].pop()
            assert popped is item
            item.priorSite=item.nextSite=item.childItem=None
            item=nxt
        self.first=self.last=self.routes=None


class Dense:
    def __init__(self,values,capacity):
        self.n=len(values); self.depth=0; self.parent=None
        self.encoding_mark=Encoding(capacity); self.encoding_depth=DepthEncoding(capacity)
        self.routes=[[] for _ in range(self.n+2)]
        self.views=[self]
        self.table=StaticRMQ([(h,p) for p,h in enumerate(values)],key=lambda item:item[0])
        self.suffix=[0]*(self.n+1); stack=[]
        for p in range(self.n-1,-1,-1):
            h=values[p]
            while stack and values[stack[-1]]<=h: stack.pop()
            q=stack[-1] if stack else self.n
            self.suffix[p]=(q-p)*h+self.suffix[q]; stack.append(p)
        self.physical=DensePhysical(values,self.routes)

    def ensure_at(self,p):
        return self.physical.site(p)

    def rmq(self,l,r,il=True,ir=True):
        a=l.p+int(not il or l.p<0); b=r.p-int(not ir or r.p==self.n)
        return self.table.best(a,b)

    def score(self,s):
        return self.suffix[s.p]

    def tag(self,l,r,il=True,ir=True):
        return -1

    def close(self):
        self.physical.explicit_close()
        self.views.clear()


class Window:
    def __init__(self,parent,delta):
        self.n=parent.n; self.parent=parent; self.depth=parent.depth+1
        self.views=parent.views; self.routes=parent.routes
        self.encoding_mark=parent.encoding_mark; self.encoding_depth=parent.encoding_depth
        self.atoms=[]
        def gap(lo,hi):
            if lo>hi: return
            s,t=parent.ensure_at(lo),parent.ensure_at(hi)
            h,p=parent.rmq(s,t)
            parent.ensure_at(p)
            self.atoms.append(Atom(lo,hi,h,p,False))
        lo=0
        for p,h in delta:
            assert parent.physical.known(p)
            gap(lo,p-1)
            self.atoms.append(Atom(p,p,h,p,True))
            lo=p+1
        gap(lo,self.n-1)
        self.changed=bool(delta)
        self._candidate_lists()
        self._startup_geometry()
        sites=self._seed_order()
        # A pointer for each changed singleton is already in the parent.
        # Every non-edited gap bounded by these sites agrees with the parent.
        pdir=parent.physical
        def gap_win(l,r):
            return parent.rmq(pdir.site(l),pdir.site(r),False,False)
        def gap_tag(l,r):
            return parent.tag(pdir.site(l),pdir.site(r),False,False)
        # Native edited sites are sorted in delta, as are real initial sites.
        # A single advancing cursor determines their new depth without lookup.
        ix=0
        def site_tag(p):
            nonlocal ix
            while ix<len(delta) and delta[ix][0]<p: ix+=1
            if ix<len(delta) and delta[ix][0]==p: return self.depth
            s=pdir.site(p)
            return parent.tag(s,s)
        self.physical=Physical(self,sites,self.encoding_mark,self.encoding_depth,
                               gap_win,site_tag,gap_tag,self.routes)
        assert len(self.views)==self.depth
        self.views.append(self)
        self._initial_ranges()
        self._initial_scores()

    def _candidate_lists(self):
        atoms=self.atoms; m=len(atoms); stack=[]
        for i in range(m-1,-1,-1):
            a=atoms[i]
            while stack and atoms[stack[-1]].h<=a.h: stack.pop()
            if stack:
                a.successor=stack[-1]
                atoms[a.successor].forward_sources.append(i)
            stack.append(i)
        for i,a in enumerate(atoms):
            j=i+1
            while 0<=j<m:
                a.candidates.append(Candidate(j,a.lo-1))
                if atoms[j].h>a.h: break
                j=atoms[j].successor

    def _sweep(self,atom,heights,reverse):
        if atom.edited:
            return [atom.peak for _ in heights]
        p=self.parent; directory=p.physical
        at=directory.site(atom.hi if reverse else atom.lo)
        stop=atom.lo if reverse else atom.hi
        found=[]
        for h in heights:
            while True:
                is_hit=at.h>=h if reverse else at.h>h
                if is_hit:
                    found.append(at.p); break
                assert at.p!=stop
                other=at.priorSite if reverse else at.nextSite
                left,right=(other,at) if reverse else (at,other)
                if left.right_gap is not None and qualifies(left.right_gap.heightWinner,h,reverse):
                    at=p.generic(left,right,h,reverse)
                    found.append(at.p); break
                at=other
        return found

    def _startup_geometry(self):
        atoms=self.atoms
        for a in atoms:
            answers=self._sweep(a,(atoms[i].h for i in a.forward_sources),False)
            a.forward_seeds=answers
            for i,p in zip(a.forward_sources,answers): atoms[i].full_hit=p
            requests=[c for c in a.candidates if atoms[c.target].h<=a.h]
            answers=self._sweep(a,(atoms[c.target].h for c in requests),True)
            a.reverse_seeds=answers
            for c,p in zip(requests,answers): c.cut=p

    def _seed_order(self):
        rows=[]; pdir=self.parent.physical
        for i,a in enumerate(self.atoms):
            previous=-1
            for p in merge(sorted((a.lo,a.peak,a.hi)),a.forward_seeds,reversed(a.reverse_seeds)):
                if p!=previous:
                    assert pdir.known(p)
                    rows.append((p,a.h if a.edited else pdir.site(p).h,i))
                    previous=p
            a.forward_seeds.clear(); a.reverse_seeds.clear(); a.forward_sources.clear()
        return rows

    def _source_domains(self):
        domains=[]
        for i,a in enumerate(self.atoms):
            ceiling=a.hi; reverse=[]; prior=None
            for c in a.candidates:
                j=c.target; target=self.atoms[j]
                floor=c.cut+1
                if floor<=ceiling:
                    lower=target.lo if prior is None else self.atoms[prior].full_hit
                    upper=a.full_hit if target.h>a.h else target.peak
                    assert lower<=upper
                    reverse.append(Domain(floor,ceiling,j,lower,upper))
                    ceiling=floor-1
                prior=j
            if ceiling>=a.lo: reverse.append(Domain(a.lo,ceiling,-1))
            domains.extend(reversed(reverse))
            a.candidates.clear()
        return domains

    def _partial(self,site,atom):
        if atom.edited:
            pair=(site.h,site.p)
            site.area_parts=(None,pair,None,pair); return
        p=self.parent; d=p.physical
        a,x,b=d.site(atom.lo),d.site(site.p),d.site(atom.hi)
        site.area_parts=(p.rmq(a,x,True,False),p.rmq(a,x),
                         p.rmq(x,b,False,True),p.rmq(x,b))

    def _initial_ranges(self):
        atoms=self.atoms
        self.macro=StaticRMQ([(a.h,a.peak) for a in atoms],key=lambda v:v[0])
        self.domains=domains=self._source_domains()
        di=ai=0; p=self.physical.first
        while p is not self.physical.last:
            q=p.nextSite
            if p.right_gap is not None:
                while domains[di].hi < p.p+1: di+=1
                while atoms[ai].hi < p.p+1: ai+=1
                assert domains[di].hi >= q.p-1
                p.right_gap.domain=domains[di]; p.right_gap.atom=ai
            if q is not self.physical.last:
                while domains[di].hi<q.p: di+=1
                q.domain=domains[di]
                self._partial(q,atoms[q.atom])
            p=q

    def _initial_scores(self):
        p=self.parent
        for a in reversed(self.atoms):
            if a.full_hit==-1: a.score=(self.n-a.peak)*a.h
            else:
                z=a.full_hit; b=self.atoms[a.successor]
                tail=b.score if b.edited else p.score(p.physical.site(z))+b.correction
                a.score=(z-a.peak)*a.h+tail
            if not a.edited: a.correction=a.score-p.score(p.physical.site(a.peak))

    def tag(self,l,r,il=True,ir=True):
        return self.physical.depth_rmq(l,r,il,ir)

    def rmq(self,l,r,il=True,ir=True):
        if l.p+int(not il or l.p<0)>r.p-int(not ir or r.p==self.n): return None
        depth=self.tag(l,r,il,ir)
        if depth<0:
            base=self.views[0]
            return base.rmq(base.physical.site(l.p),base.physical.site(r.p),il,ir)
        u=self.views[depth]; directory=u.physical
        if l.p==-1: left=directory.site(0); il=True
        else: left=directory.site(l.p)
        if r.p==self.n: right=directory.site(self.n-1); ir=True
        else: right=directory.site(r.p)
        a,b=left.atom,right.atom
        if a==b:
            # The interval contains an edited singleton of this exact owner.
            assert u.atoms[a].edited and left is right and il and ir
            return left.h,left.p
        return winner(winner(left.area_parts[2+int(il)],right.area_parts[int(ir)]),
                      u.macro.best(a+1,b-1))

    def ensure_at(self,p):
        route=self.routes[p+1]
        while len(route)<=self.depth:
            child=self.views[len(route)]
            parent_site=route[-1]
            left,right=child.physical.get_child_bracket(parent_site)
            child._register(left,right,parent_site)
        return route[self.depth]

    def _register(self,l,r,x):
        parent=self.parent; pd=parent.physical
        a,b=pd.site(l.p),pd.site(r.p)
        i=l.right_gap.atom
        left=parent.rmq(a,x,False,False) if x.p-l.p>1 else None
        right=parent.rmq(x,b,False,False) if r.p-x.p>1 else None
        lt=parent.tag(a,x,False,False) if left is not None else -1
        rt=parent.tag(x,b,False,False) if right is not None else -1
        item=self.physical.new_site(l,r,x.p,x,x.h,i,left,right,lt,parent.tag(x,x),rt)
        self._partial(item,self.atoms[i])
        return item

    def generic(self,l,r,h,reverse):
        """Find the directional first hit strictly in this certified proper gap."""
        assert l.right_gap is not None and qualifies(l.right_gap.heightWinner,h,reverse)
        parent=self.parent; pd=parent.physical
        a,b=pd.site(l.p),pd.site(r.p)
        def compare(k):
            if reverse:
                if qualifies(parent.rmq(k,b,False,False),h,True): return 1
                return 0 if k.h>=h else -1
            if qualifies(parent.rmq(a,k,False,False),h,False): return -1
            return 0 if k.h>h else 1
        x,y=pd.seek(a,b,compare)
        hit=x if y is None else parent.generic(x,y,h,reverse)
        return self._register(l,r,hit)

    def _native(self,s,h):
        d=s.domain
        if d.target<0: return None
        if s.witness is not None: return s.witness
        p=self.physical
        previous,following=p.neighbor_marks(s)
        low=following.witness if following is not None and following.domain is d else p.site(d.lower)
        high=previous.witness if previous is not None and previous.domain is d else p.site(d.upper)
        origin=p.site(self.atoms[d.target].lo)
        def compare(k):
            if qualifies(self.rmq(origin,k,True,False),h,False): return -1
            return 0 if k.h>h else 1
        if compare(low)==0: return low
        if compare(high)==0: return high
        a,b=p.seek(low,high,compare)
        hit=a if b is None else self.generic(a,b,h,False)
        s.witness=hit; p.mark(s)
        return hit

    def score(self,s):
        if s.memo is not None: return s.memo
        parent=self.parent; pd=parent.physical
        if not self.changed:
            result=parent.score(pd.site(s.p))
        else:
            a=self.atoms[s.atom]
            if a.edited: result=a.score
            else:
                h,w=self.rmq(s,self.physical.site(a.hi))
                if h==a.h: result=parent.score(pd.site(s.p))+a.correction
                else:
                    hit=self._native(s,h)
                    self.ensure_at(w)
                    z=self.n; tail=0
                    if hit is not None:
                        z=hit.p; target=self.atoms[hit.atom]
                        tail=target.score if target.edited else parent.score(pd.site(z))+target.correction
                    result=parent.score(pd.site(s.p))-parent.score(pd.site(w))+(z-w)*h+tail
        s.memo=result
        return result

    def close(self):
        self.physical.explicit_close()
        assert self.views[-1] is self
        self.views.pop()
        self.domains.clear(); self.atoms.clear()


def merge_edits(a,b):
    result=[]; i=j=0
    while i<len(a) and j<len(b):
        if a[i][0]<b[j][0]:
            result.append(a[i]); i+=1
        else:
            if a[i][0]==b[j][0]: i+=1
            result.append(b[j]); j+=1
    result.extend(a[i:]); result.extend(b[j:])
    return result


class Online:
    """assign(p, value); query(l, r) includes both endpoints."""
    def __init__(self,values):
        self.values=list(values)
        if not self.values: raise ValueError("empty array")
        self.n=len(self.values)
        self.h=max(1,(self.n-1).bit_length()); self.capacity=1<<self.h
        self.tick=self.capacity; self.base=None
        self.windows=[None]*self.h; self.edits=[None]*self.h
        # Make dense preprocessing explicit at construction, even for q=0.
        self._phase_begin()

    def _phase_begin(self):
        if self.base is not None: self._release(0,all_windows=True); self.base.close()
        self.tick=0; self.edits=[None]*self.h
        self.base=Dense(self.values,self.capacity)

    def _release(self,tick,all_windows=False):
        for i in range(self.h):
            if (all_windows or tick%(1<<i)==0) and self.windows[i] is not None:
                self.windows[i].close(); self.windows[i]=None

    def _open(self):
        if self.tick==self.capacity: self._phase_begin()
        else: self._release(self.tick)
        for i in range(self.h-1,-1,-1):
            size=1<<i
            if self.tick%size: continue
            parent=self.base if i==self.h-1 else self.windows[i+1]
            delta=self.edits[i] if self.tick&size else ()
            self.windows[i]=Window(parent,delta)
        return self.windows[0]

    def _commit(self,batch):
        for i in range(self.h):
            if self.edits[i] is None:
                self.edits[i]=batch; break
            batch=merge_edits(self.edits[i],batch); self.edits[i]=None
        self.tick+=1

    def assign(self,p,value):
        if not 0<=p<self.n: raise IndexError(p)
        w=self._open(); w.ensure_at(p)
        self.values[p]=value; self._commit([(p,value)])

    def query(self,l,r):
        if not 0<=l<=r<self.n: raise IndexError((l,r))
        w=self._open(); a,b=w.ensure_at(l),w.ensure_at(r)
        h,p=w.rmq(a,b)
        result=w.score(a)-w.score(w.ensure_at(p))+(r-p+1)*h
        self._commit([])
        return result

    def close(self):
        if self.base is not None:
            self._release(0,all_windows=True); self.base.close(); self.base=None
