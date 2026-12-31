"""Online range-maximum under (old -> two adjacent children) refinements.

Labels are integers in [0, ceil(log2(2N))]. The two new labels have max old.
Given entry handles, inclusive RMQ is worst-case O(1); each refinement is
O(1) amortized over a directory lifetime and space is linear. All bit strings
fit a constant multiple of the phase's log N-bit address word. See
../temporal_small_rmq.md. This specializes to snapshot patch *depths*.
"""
from math import isqrt


class DepthEncoding:
    def __init__(self, phase_capacity):
        self.w = max(4,(2*phase_capacity).bit_length())
        self.span = max(2,isqrt(self.w))
        self.slots = 2*self.span+1
        self.slot_width = (self.slots-1).bit_length()+1
        self.label_width = self.w.bit_length()+1
        self.label_mask = (1 << (self.label_width-1))-1
        self.position_unit = sum(1 << (i*self.slot_width) for i in range(self.slots))
        self.position_guards = self.position_unit << (self.slot_width-1)
        self.value_unit = sum(1 << (i*self.label_width) for i in range(self.slots))
        self.value_guards = self.value_unit << (self.label_width-1)
        self.row_unit = sum(1 << (i*self.slots) for i in range(self.slots))
        self.which_slot = [k for k in range(self.slots) for _ in range(self.slot_width)]
        self.which_label = [k for k in range(self.slots) for _ in range(self.label_width)]
        self.which_row = [k for k in range(self.slots) for _ in range(self.slots)]
        self.path_width = 4*self.w+8


class Entry:
    def __init__(self, label):
        self.label = label
        self.owner = None
        self.slot = 0


class WordDirectory(Entry):
    def __init__(self, encoding, children):
        super().__init__(-1)
        self.encoding = encoding
        self.macro = None
        self.reset(children)

    def reset(self, children):
        self.members = []
        self.order = self.matrix = self.sorted_labels = 0
        for member in children:
            self.insert(len(self.members),member)

    def rank(self, member):
        e = self.encoding
        digits = self.order ^ (member.slot*e.position_unit)
        matches = e.position_guards & ~((digits | e.position_guards)-e.position_unit)
        return e.which_slot[(matches & -matches).bit_length()-1]

    def at(self, rank):
        e = self.encoding
        slot = (self.order >> (rank*e.slot_width)) & ((1 << (e.slot_width-1))-1)
        return self.members[slot]

    def _insert_label(self, pos, value, old_length):
        e = self.encoding
        # matrix rows are ordered by numeric label. Columns are physical order.
        left_columns = ((1 << pos)-1)*e.row_unit
        matrix = (self.matrix & left_columns) | ((self.matrix & ~left_columns) << 1)
        ge = e.value_guards & ((self.sorted_labels | e.value_guards)-value*e.value_unit)
        ge &= (1 << (old_length*e.label_width))-1
        row = e.which_label[(ge & -ge).bit_length()-1] if ge else old_length
        cut = (1 << (row*e.slots))-1
        matrix = (matrix & cut) | ((matrix & ~cut) << e.slots)
        self.matrix = matrix | (1 << (row*e.slots+pos))
        shift = row*e.label_width
        low = (1 << shift)-1
        digits = self.sorted_labels
        self.sorted_labels = (digits & low) | (value << shift) | ((digits & ~low) << e.label_width)
        self.label = (self.sorted_labels >> (old_length*e.label_width)) & e.label_mask

    def overwrite_label(self, pos, value):
        e = self.encoding
        selected = self.matrix & (e.row_unit << pos)
        row = e.which_row[selected.bit_length()-1]
        low_rows = (1 << (row*e.slots))-1
        matrix = (self.matrix & low_rows) | ((self.matrix >> e.slots) & ~low_rows)
        left_columns = ((1 << pos)-1)*e.row_unit
        self.matrix = (matrix & left_columns) | ((matrix & ~left_columns) >> 1)
        low_fields = (1 << (row*e.label_width))-1
        self.sorted_labels = ((self.sorted_labels & low_fields) |
                              ((self.sorted_labels >> e.label_width) & ~low_fields))
        self._insert_label(pos,value,len(self.members)-1)

    def insert(self, pos, member):
        e = self.encoding
        slot = len(self.members)
        self.members.append(member)
        member.slot, member.owner = slot,self
        shift = pos*e.slot_width
        low = (1 << shift)-1
        self.order = (self.order & low) | (slot << shift) | ((self.order & ~low) << e.slot_width)
        self._insert_label(pos,member.label,slot)

    def interval(self, lo, hi):
        if lo > hi:
            return -1
        e = self.encoding
        columns = ((1 << (hi+1))-(1 << lo))*e.row_unit
        row = e.which_row[(self.matrix & columns).bit_length()-1]
        return (self.sorted_labels >> (row*e.label_width)) & e.label_mask

    def split(self):
        e = self.encoding
        assert len(self.members)==e.slots
        ordered = [self.at(i) for i in range(e.slots)]
        self.reset(ordered[:e.span])
        return WordDirectory(e,ordered[e.span:])


class MacroNode:
    def __init__(self, block=None):
        self.parent = self.left = self.right = None
        self.block = block
        self.size = 1
        self.prefix = self.suffix = None
        self.path = 0
        self.label = -1 if block is None else block.label
        if block is not None:
            block.macro = self

    def adopt(self, left, right):
        self.left, self.right = left,right
        left.parent = right.parent = self
        self.size = left.size + right.size
        self.label = max(left.label,right.label)


class MacroRanges:
    def __init__(self, encoding, block):
        self.encoding = encoding
        self.root = MacroNode(block)
        self.refresh(self.root)
        self.rebuild_work = self.rebuilds = 0

    def refresh(self, leaf):
        path_length = 0
        node = leaf
        while node.parent is not None:
            path_length += 1
            node = node.parent
        assert path_length < self.encoding.path_width
        prefix = [-1]*(path_length+1)
        suffix = [-1]*(path_length+1)
        bits = 0
        node = leaf
        for depth in range(path_length,0,-1):
            parent = node.parent
            prefix[depth-1],suffix[depth-1] = prefix[depth],suffix[depth]
            if parent.left is node:
                suffix[depth-1] = max(suffix[depth-1],parent.right.label)
            else:
                prefix[depth-1] = max(prefix[depth-1],parent.left.label)
                bits |= 1 << (self.encoding.path_width-depth)
            node = parent
        leaf.path,leaf.prefix,leaf.suffix = bits,prefix,suffix

    def _rebuild(self, node):
        outer = node.parent
        leaves = []
        todo = [node]
        while todo:
            x = todo.pop()
            if x.block is None:
                todo.extend((x.right,x.left))
                x.left = x.right = x.parent = None
            else:
                leaves.append(x)
        def build(a,b):
            if b==a+1:
                return leaves[a]
            m=(a+b)//2
            x=MacroNode()
            x.adopt(build(a,m),build(m,b))
            return x
        new = build(0,len(leaves))
        new.parent=outer
        if outer is None:
            self.root=new
        elif outer.left is node:
            outer.left = new
        else:
            assert outer.right is node
            outer.right = new
        for leaf in leaves:
            self.refresh(leaf)
        self.rebuilds += 1
        self.rebuild_work += len(leaves)

    def split(self, left_block, right_block):
        node = left_block.macro
        old_label = node.label
        node.block = node.prefix = node.suffix = None
        left,right = MacroNode(left_block),MacroNode(right_block)
        node.adopt(left,right)
        assert node.label==old_label
        bad=None
        while node.parent is not None:
            node=node.parent
            node.size += 1
            if 4*max(node.left.size,node.right.size)>3*node.size:
                bad=node
        if bad is not None:
            self._rebuild(bad)
        else:
            self.refresh(left)
            self.refresh(right)

    def strict_between(self, left, right):
        a,b = left.macro,right.macro
        assert a is not b
        d = self.encoding.path_width - (a.path ^ b.path).bit_length()
        return max(a.suffix[d+1],b.prefix[d+1])


class DepthRMQ:
    """Reuse the same DepthEncoding object throughout a phase."""
    def __init__(self, encoding, initial):
        self.encoding = encoding
        assert 0 <= initial <= encoding.w
        self.first = Entry(initial)
        block = self.first
        for _ in range(4):
            block = WordDirectory(encoding,[block])
        self.macros=MacroRanges(encoding,block)
        self.small_splits=0

    @classmethod
    def from_labels(cls, encoding, labels):
        """Build from a nonempty sequence in linear total time, returning handles."""
        suffix=list(labels)
        if not suffix:
            raise ValueError('at least one depth label is required')
        for i in range(len(suffix)-2,-1,-1):
            suffix[i]=max(suffix[i],suffix[i+1])
        result=cls(encoding,suffix[0])
        handles=[result.first]
        for i in range(len(suffix)-1):
            handles.append(result.refine(handles[-1],labels[i],suffix[i+1]))
        return result,handles

    def refine(self, handle, left_label, right_label):
        """Reuse the existing handle for the left fragment; return the right."""
        assert min(left_label,right_label)>=0 and max(left_label,right_label)==handle.label
        handle.label=left_label
        result=Entry(right_label)
        left,right=handle,result
        block=left.owner
        while True:
            pos=block.rank(left)
            block.overwrite_label(pos,left.label)
            block.insert(pos+1,right)
            if len(block.members) < self.encoding.slots:
                break
            self.small_splits+=1
            right=block.split()
            left=block
            block=left.owner
            if block is None:
                self.macros.split(left,right)
                break
        return result

    def range(self, first, last):
        """Inclusive range of current entries, supplied in physical order."""
        left,right=first,last
        value=-1
        for level in range(4):
            a,b=left.owner,right.owner
            cut=int(level!=0)
            lo,hi=a.rank(left)+cut,b.rank(right)-cut
            if a is b:
                return max(value,a.interval(lo,hi))
            value=max(value,a.interval(lo,len(a.members)-1),b.interval(0,hi))
            left,right=a,b
        return max(value,self.macros.strict_between(left,right))

    def close(self):
        """Dispose of every macro and small block in O(live words)."""
        if self.first is None:
            return
        self.first=None
        todo=[self.macros.root]
        self.macros.root=None
        while todo:
            obj=todo.pop()
            if isinstance(obj,MacroNode):
                if obj.block is not None:
                    todo.append(obj.block)
                else:
                    todo.extend((obj.left,obj.right))
                obj.parent=obj.left=obj.right=obj.block=None
                obj.prefix=obj.suffix=None
            elif isinstance(obj,WordDirectory):
                todo.extend(obj.members)
                obj.members.clear()
                obj.macro=obj.owner=None
            else:
                obj.owner=None


def check():
    from random import Random
    rng=Random(20261118)
    histories=queries=small_splits=macro_rebuilds=0
    for cap in (3,27,160,1600,8192):
        e=DepthEncoding(cap)
        for mode in range(6):
            ds=DepthRMQ(e,e.w)
            entries=[ds.first]
            for step in range(1,cap):
                idx=0 if mode==0 else len(entries)-1 if mode==1 else rng.randrange(len(entries))
                h=entries[idx].label
                v = rng.randrange(h+1)
                if mode==4: v=h
                if mode==5: v=max(h-1,0)
                al,be=(h,v) if rng.getrandbits(1) else (v,h)
                item=ds.refine(entries[idx],al,be)
                entries.insert(idx+1,item)
                for _ in range(3):
                    l,r=sorted(rng.choices(range(len(entries)),k=2))
                    assert ds.range(entries[l],entries[r])==max(x.label for x in entries[l:r+1])
                    queries+=1
            for _ in range(cap):
                l,r=sorted(rng.choices(range(len(entries)),k=2))
                assert ds.range(entries[l],entries[r])==max(x.label for x in entries[l:r+1])
                queries+=1
            histories+=1
            small_splits+=ds.small_splits
            macro_rebuilds+=ds.macros.rebuilds
            ds.close()
            assert all(item.owner is None for item in entries)
    print(dict(histories=histories,queries=queries,small_splits=small_splits,
               macro_rebuilds=macro_rebuilds))


if __name__=='__main__':
    check()
