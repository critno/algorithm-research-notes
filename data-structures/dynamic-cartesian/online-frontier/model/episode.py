"""Binary wire schedules. The local kernel takes one point's trace.
A trace entry is None, or (joining, side, gap), where gap is the ordered
pair of endpoint IDs in increasing physical order. State 0 and last are singletons.
Products may belong to any total monoid. The checkers use literal tuples.
"""
from dataclasses import dataclass

@dataclass
class Group:
    side: int
    b: int
    d: int
    q: int
    r: int
    # alpha and beta for reading from the pivot
    prev: int = 0
    nxt: int = 0

    def reverse(self, which=None):
        if which is None: which = self.side
        return self.q > self.r if which == 0 else self.q < self.r

    def read(self):
        return self.slot(self.side, self.nxt if self.reverse() else self.prev)

    def slot(self, which, trim):
        # Time and gap of the anchor distinguish repeated encounters.
        q, t = (self.r, self.d) if self.reverse(which) else (self.q, self.b)
        return q, t, which, self.reverse(which), trim

def episodes(trace):
    stacks = [[], []]
    byside = [[], []]
    for t, event in enumerate(trace, 1):
        if event is None:
            continue
        join, s, r = event
        stack = stacks[s]
        if join:
            stack.append((t,r))
            continue
        while True:
            b,q = stack[-1]
            byside[s].append(Group(s,b,t,q,r))
            # A cut farther from the pivot than the join removes only a prefix.
            if (r < q if s == 0 else r > q):
                break
            stack.pop()
            if q == r:
                break
    assert not any(stacks)
    return byside

class Tree:
    """Laminar intervals, a leaf for every state. Root is artificial."""
    def __init__(self, groups, T):
        self.end = T+1
        self.groups = groups
        self.birth = [[] for _ in range(T+1)]
        self.death = [[] for _ in range(T+1)]
        for g in groups: # increasing d, decreasing b on ties
            self.birth[g.b].append(g)
            self.death[g.d].append(g)
        for bucket in self.birth:
            for a,b in zip(bucket,bucket[1:]):
                b.prev = a.d
        for bucket in self.death:
            for a,b in zip(bucket,bucket[1:]):
                b.nxt = a.b
        # None represents a leaf, indices 0.. correspond to inner nodes.
        self.nodes = [None]
        self.depth = [0]
        self.parent = [-1]
        self.children = [[]]
        self.gap = [None]*(T+1)
        self.low = []
        stack = [0]
        for t in range(T+1):
            while stack[-1] and self.nodes[stack[-1]].d <= t:
                stack.pop()
            for g in reversed(self.birth[t]):
                p = stack[-1]
                assert p == 0 or g.d <= self.nodes[p].d
                i = len(self.nodes)
                self.children[p].append((t,i))
                self.nodes.append(g)
                self.children.append([])
                self.depth.append(self.depth[p]+1)
                self.parent.append(p)
                stack.append(i)
            self.low.append(stack[-1])
            self.children[stack[-1]].append((t,None))
        for i,a in enumerate(self.children):
            for (_,l),(t,r) in zip(a,a[1:]):
                self.gap[t] = (self.depth[i],t,i,l,r)

    def cover(self, other):
        """LCA in self of b-1,d for all nodes [b,d) of other.
        Return ancestor index, and outer-side trim times in both directions.
        """
        bounds = [None]*len(other.nodes)
        for i in range(len(other.nodes)-1,0,-1):
            g = other.nodes[i]
            # Internal gaps b+1 ... d-1, plus the two boundary gaps b,d.
            vals = []
            for j,(t,c) in enumerate(other.children[i]):
                if j:
                    vals.append(self.gap[t])
                if c is not None:
                    vals.extend(bounds[c])
            bounds[i] = extreme(vals)
            vals.extend((self.gap[g.b], self.gap[g.d]))
            first,last = extreme(vals)
            p = first[2]
            assert p == last[2]
            l,r = first[3],last[4]
            yield g, p, (self.nodes[l].d if l else 0), (self.nodes[r].b if r else 0)

    def prefix(self, table, one, mul):
        val = [one]
        for i,g in enumerate(self.nodes[1:],1):
            a = val[self.parent[i]]
            b = table[g.read()]
            val.append(mul(b,a) if g.side == 0 else mul(a,b))
        return val

def extreme(vals):
    if not vals:
        return ()
    return (min(vals, key=lambda e:(e[0],e[1])),
            min(vals, key=lambda e:(e[0],-e[1])))

class Star:
    def __init__(self, trace):
        self.T = len(trace)
        self.tree = [Tree(gs,self.T) for gs in episodes(trace)]

    def publish(self, table, point, one, mul):
        """Write the groups containing point. No write before all reads."""
        a,b = self.tree
        left,right = [tree.prefix(table,one,mul) for tree in self.tree]
        for s,other in enumerate(self.tree):
            for (g,l,dl,bl),(_,r,dr,br) in zip(a.cover(other),b.cover(other)):
                # r=q uses forward time on both sides.
                alpha = (br if g.reverse(1-s) else dr) if s==0 else (bl if g.reverse(1-s) else dl)
                table[g.slot(1-s,alpha)] = mul(mul(left[l],point),right[r])

    def prefill(self, table, s, one, mul):
        """All nonempty near-side prefixes of equal-b or equal-d families."""
        tree = self.tree[s]
        vals = {id(g):table[g.read()] for g in tree.groups}
        for rev,buckets in enumerate((tree.birth,tree.death)):
            for bucket in buckets:
                acc = one
                for g in reversed(bucket):
                    v = vals[id(g)]
                    acc = mul(v,acc) if s==0 else mul(acc,v)
                    k = ((g.r,g.d,s,True,g.nxt) if rev else
                         (g.q,g.b,s,False,g.prev))
                    table[k] = acc

    def slices(self, table, point, intervals, one, mul):
        """Products of pivot components common to disjoint closed time intervals."""
        pre = [t.prefix(table,one,mul) for t in self.tree]
        last = -1
        for l,r in intervals:
            assert last < l <= r
            last = r
            parts = []
            for t,p in zip(self.tree,pre):
                i = t.low[l]
                while i and t.nodes[i].d <= r:
                    i = t.parent[i]
                parts.append(p[i])
            yield mul(mul(parts[0],point),parts[1])

def repair(table, u, v, before, after, points, one, mul, adding):
    """Remove or add ALL occurrences of edge (u,v) at once.
    before/after are the two endpoint stars, built from their two traces.
    """
    if adding:
        before[0].prefill(table,0,one,mul)
        before[1].prefill(table,1,one,mul)
        pending = {}
        for j in (0,1):
            cross = [g for g in after[j].tree[1-j].groups if g.q == g.r == (u,v)]
            spans = [(g.b-1,g.d) for g in cross]
            # Distinct occurrences of one edge may have a common endpoint
            # state after enlarging. Scan [b-1,d] by adjacent-gap minima.
            other = before[1-j]
            pre = [t.prefix(table,one,mul) for t in other.tree]
            for g,(l,r) in zip(cross,spans):
                z = [p[min(t.gap[l+1:r+1])[2]] for t,p in zip(other.tree,pre)]
                pending[g.read()] = mul(mul(z[0],points[(v,u)[j]]),z[1])
        table.update(pending)
    for x,star in zip((u,v),after):
        star.publish(table,points[x],one,mul)
