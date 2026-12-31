"""Deterministic physical storage for the rank-free online time-window solver.

A single array of coordinate stacks is shared by the live window chain. There
is no hash table, global sorted-array splice, or coordinate scan at a search.
The two outside sentinels are normal routed handles, but never raw pieces.
External depth tags use -1 for the dense base. The packed refinement backend
stores tag+1, allowing its neutral value to stay separate.
"""
from dataclasses import dataclass
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'temporal_overlay'))
from finger_directory import FingerDirectory
from marked_directory import MarkedDirectory
from small_depth_rmq import DepthRMQ


@dataclass(slots=True,eq=False)
class Site:
    p: int
    h: object = None
    atom: object = None
    parentSite: object = None
    domain: object = None
    area_parts: object = None
    memo: object = None
    witness: object = None
    finger: object = None
    fwItem: object = None
    rvItem: object = None
    childItem: object = None
    priorSite: object = None
    nextSite: object = None
    right_gap: object = None
    tagHandle: object = None


@dataclass(slots=True,eq=False)
class Gap:
    heightWinner: object
    atom: object = None
    domain: object = None
    tagHandle: object = None


class Physical:
    def __init__(self,window,ordered_real_sites,encoding_mark,encoding_depth,
                 initial_gap_winner,initial_site_lambda,initial_gap_lambda,routes):
        self.n=window.n
        self.depth=window.depth
        self.parent=None if window.parent is None else window.parent.physical
        self.routes=routes
        self.active_child=None
        self.satellite=None
        self.fingers=FingerDirectory(-1,self.n)
        self.fw=MarkedDirectory(encoding_mark,None)
        self.rv=MarkedDirectory(encoding_mark,None)
        self.first=Site(-1)
        self.last=Site(self.n)
        self.first.finger=self.fingers.first
        self.last.finger=self.fingers.last
        self.first.finger.payload,self.last.finger.payload=self.first,self.last
        self.first.fwItem=self.fw.first
        self.last.rvItem=self.rv.first
        self._route(self.first)
        old=self.first
        cells=[]
        tags=[]
        for p,h,atom in ordered_real_sites:
            assert old.p<p<self.n
            item=Site(p,h,atom)
            self._route(item)
            item.finger=self.fingers.insert_after(old.finger,p,item)
            item.fwItem=self.fw.add_after(old.fwItem,item)
            old.nextSite,item.priorSite=item,old
            if p-old.p>1:
                gap=Gap(initial_gap_winner(old.p,p))
                old.right_gap=gap
                cells.append(gap)
                tags.append(initial_gap_lambda(old.p,p)+1)
            cells.append(item)
            tags.append(initial_site_lambda(p)+1)
            old=item
        self._route(self.last)
        self.last.fwItem=self.fw.add_after(old.fwItem,self.last)
        old.nextSite,self.last.priorSite=self.last,old
        if self.n-old.p>1:
            gap=Gap(initial_gap_winner(old.p,self.n))
            old.right_gap=gap
            cells.append(gap)
            tags.append(initial_gap_lambda(old.p,self.n)+1)
        right=self.last
        while right.priorSite is not None:
            left=right.priorSite
            left.rvItem=self.rv.add_after(right.rvItem,left)
            right=left
        self.depths,handles=DepthRMQ.from_labels(encoding_depth,tags)
        for cell,handle in zip(cells,handles):
            cell.tagHandle=handle
        if self.parent is not None:
            parent=self.parent
            assert parent.active_child is None
            self.satellite=MarkedDirectory(encoding_mark,self.first)
            current=parent.first
            current.childItem=self.satellite.first
            while current.nextSite is not None:
                after=current.nextSite
                after.childItem=self.satellite.add_after(current.childItem)
                current=after
            current=self.first
            while current is not None:
                marker=current.parentSite.childItem
                marker.payload=current
                self.satellite.mark(marker)
                current=current.nextSite
            parent.active_child=self

    def _route(self,item):
        route=self.routes[item.p+1]
        assert len(route)==self.depth
        item.parentSite=route[-1] if route else None
        route.append(item)

    def known(self,p):
        return len(self.routes[p+1])>self.depth

    def site(self,p):
        return self.routes[p+1][self.depth]

    @staticmethod
    def next(site,reverse=False):
        return site.priorSite if reverse else site.nextSite

    def depth_rmq(self,left,right,includeL=True,includeR=True):
        lo=left.p+int(not includeL or left is self.first)
        hi=right.p-int(not includeR or right is self.last)
        if lo>hi:
            return -1
        a=left if lo==left.p else (left.right_gap or left.nextSite)
        b=right if hi==right.p else (right.priorSite.right_gap or right.priorSite)
        return self.depths.range(a.tagHandle,b.tagHandle)-1

    def get_child_bracket(self,parentSite):
        item=parentSite.childItem
        assert item is not None and not item.marked
        lower=self.satellite.find(item).payload
        higher=lower.nextSite
        assert lower.p<parentSite.p<higher.p
        return lower,higher

    def new_site(self,l,r,p,parentSite,h,atom_id,leftWin,rightWin,
                 leftTag,ownTag,rightTag):
        assert l.nextSite is r and l.p<p<r.p and l.right_gap is not None
        assert self.parent is not None and parentSite is self.parent.site(p)
        old=l.right_gap
        item=Site(p,h,atom_id,domain=old.domain)
        self._route(item)
        assert item.parentSite is parentSite
        cells=[]
        tags=[]
        l.right_gap=None
        if l.p+1<p:
            gap=Gap(leftWin,atom_id,old.domain)
            l.right_gap=gap
            cells.append(gap); tags.append(leftTag+1)
        cells.append(item); tags.append(ownTag+1)
        if p+1<r.p:
            gap=Gap(rightWin,atom_id,old.domain)
            item.right_gap=gap
            cells.append(gap); tags.append(rightTag+1)
        handle=old.tagHandle
        assert handle.label==max(tags)
        for i,cell in enumerate(cells):
            cell.tagHandle=handle
            if i+1<len(tags):
                handle=self.depths.refine(handle,tags[i],max(tags[i+1:]))
        item.finger=self.fingers.insert_after(l.finger,p,item)
        item.fwItem=self.fw.add_after(l.fwItem,item)
        item.rvItem=self.rv.add_after(r.rvItem,item)
        l.nextSite,item.priorSite=item,l
        item.nextSite,r.priorSite=r,item
        marker=parentSite.childItem
        marker.payload=item
        self.satellite.mark(marker)
        if self.active_child is not None:
            item.childItem=self.active_child.satellite.add_after(l.childItem)
        return item

    def seek(self,left,right,compare):
        """Goal is strictly between supplied bounds; compare tests goal vs Site."""
        def guarded(leaf):
            item=leaf.payload
            if item.p<=left.p:
                return 1
            if item.p>=right.p:
                return -1
            return compare(item)
        candidate=self.fingers.predecessor_between(left.finger,right.finger,guarded)
        if candidate is not left.finger and guarded(candidate)==0:
            return candidate.payload,None
        return candidate.payload,candidate.following.payload

    def neighbor_marks(self,site):
        return self.fw.find(site.fwItem).payload,self.rv.find(site.rvItem).payload

    def mark(self,site):
        self.fw.mark(site.fwItem)
        self.rv.mark(site.rvItem)

    def explicit_close(self):
        if self.first is None:
            return
        assert self.active_child is None
        if self.parent is not None:
            parent=self.parent
            assert parent.active_child is self
            current=parent.first
            while current is not None:
                current.childItem=None
                current=current.nextSite
            self.satellite.close()
            self.satellite=None
            parent.active_child=None
        self.fw.close(); self.rv.close(); self.depths.close(); self.fingers.close()
        current=self.first
        while current is not None:
            after=current.nextSite
            popped=self.routes[current.p+1].pop()
            assert popped is current
            if current.right_gap is not None:
                gap=current.right_gap
                gap.heightWinner=gap.atom=gap.domain=gap.tagHandle=None
            current.priorSite=current.nextSite=current.parentSite=current.right_gap=None
            current.fwItem=current.rvItem=current.childItem=current.finger=current.tagHandle=None
            current.h=current.memo=current.witness=current.atom=current.domain=current.area_parts=None
            current=after
        self.first=self.last=self.parent=self.routes=None
