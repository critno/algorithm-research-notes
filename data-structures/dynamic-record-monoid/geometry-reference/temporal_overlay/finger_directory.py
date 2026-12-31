"""Insertion-only two-ended finger dictionary, using a level-linked 2–4 tree.

All heights link their nodes in list order. Nodes store a pointer to their
minimum leaf, never a mutable subtree maximum. Keys are immutable. The
caller supplies two leaf handles bracketing its explicit or implicit key and
a comparator against a probed leaf (negative/zero/positive = query <,=,>
leaf). Search returns the predecessor inclusively. Adjacent insertion is O(1)
amortized and search is O(1+log(1+min(rank distances to the answer))).
"""
from dataclasses import dataclass


@dataclass(eq=False, slots=True)
class Leaf:
    key: object
    payload: object = None
    parent: object = None
    previous: object = None
    following: object = None

    @property
    def minimum(self):
        return self


@dataclass(eq=False, slots=True)
class Branch:
    children: list
    minimum: Leaf
    parent: object = None
    previous: object = None
    following: object = None


def link_after(old, new):
    new.previous = old
    new.following = old.following
    if new.following is not None:
        new.following.previous = new
    old.following = new


class FingerDirectory:
    def __init__(self, minimum_key, maximum_key):
        self.first = Leaf(minimum_key)
        self.last = Leaf(maximum_key)
        link_after(self.first, self.last)
        self.root = Branch([self.first, self.last], self.first)
        self.first.parent = self.last.parent = self.root
        self.splits = 0

    def insert_after(self, previous, key, payload=None):
        """Insert at a handle already certified to be the strict predecessor."""
        following = previous.following
        assert following is not None and previous.key < key < following.key
        item = Leaf(key, payload, previous.parent)
        link_after(previous, item)
        node = previous.parent
        node.children.insert(node.children.index(previous) + 1, item)
        # Each overflowing internal vertex adds a new surviving branch. No
        # old minimum on this ancestral path changes: insertion was after p.
        while len(node.children) == 5:
            moved = node.children[2:]
            del node.children[2:]
            sibling = Branch(moved, moved[0].minimum, node.parent)
            for child in moved:
                child.parent = sibling
            link_after(node, sibling)
            self.splits += 1
            if node.parent is None:
                self.root = Branch([node, sibling], node.minimum)
                node.parent = sibling.parent = self.root
                break
            parent = node.parent
            parent.children.insert(parent.children.index(node) + 1, sibling)
            node = parent
        return item

    @staticmethod
    def _in_block_pair(left, right, compare):
        # Given adjacent left <= right, with the query guaranteed in their
        # union, choose its block and descend. None denotes a missing neighbor.
        if left is None:
            node = right
        elif right is None or compare(right.minimum) < 0:
            node = left
        else:
            node = right
        while isinstance(node, Branch):
            children = node.children
            for child in reversed(children[1:]):
                if compare(child.minimum) >= 0:
                    node = child
                    break
            else:
                node = children[0]
        return node

    def predecessor_between(self, lower, upper, compare):
        """Return rightmost key <= query, using inclusive bracketing handles."""
        # compare performs arbitrary constant-time domain logic. Guards for
        # scans beyond a geometric clip belong to that domain's implementation.
        assert lower.key <= upper.key
        lo, hi = lower, upper
        while True:
            right = lo.following
            if (right is None or right.following is None or
                    compare(right.following.minimum) < 0):
                return self._in_block_pair(lo, right, compare)
            left = hi.previous
            if left is None or compare(left.minimum) >= 0:
                return self._in_block_pair(left, hi, compare)
            lo, hi = lo.parent, hi.parent
            assert lo is not None and hi is not None

    def close(self):
        """Break tree and horizontal-link cycles at whole-window expiry."""
        if self.root is None:
            return
        todo = [self.root]
        self.root = self.first = self.last = None
        while todo:
            item = todo.pop()
            item.parent = item.previous = item.following = None
            if isinstance(item, Branch):
                todo.extend(item.children)
                item.children.clear()
                item.minimum = None
            else:
                item.payload = None


def check():
    from bisect import bisect_left, bisect_right
    from itertools import permutations
    from random import Random

    rng = Random(20261118)
    histories = calls = max_probes = max_splits = 0
    for n in (1, 2, 3, 4, 7, 16, 63, 257, 4096):
        pool = [2 * i for i in range(n)]
        if n <= 4:
            histories_here = permutations(pool)
        else:
            histories_here = [pool, pool[::-1], rng.sample(pool, n)]
        for order in histories_here:
            tree = FingerDirectory(-2, 2*n)
            keys = [-2, 2*n]
            handles = [tree.first, tree.last]
            def one(query, first, last):
                nonlocal calls, max_probes
                probes = 0
                def compare(candidate):
                    nonlocal probes
                    probes += 1
                    return (query > candidate.key) - (query < candidate.key)
                leaf = tree.predecessor_between(handles[first],handles[last],compare)
                target = bisect_right(keys, query) - 1
                assert leaf is handles[target]
                distance = min(target-first, last-target)
                assert probes <= 5*(distance+1).bit_length()+6
                calls += 1
                max_probes = max(max_probes, probes)
            for x in order:
                j = bisect_left(keys, x)
                new = tree.insert_after(handles[j-1], x, x*x)
                keys.insert(j, x)
                handles.insert(j, new)
                for _ in range(4):
                    a, b = sorted(rng.choices(range(len(keys)), k=2))
                    one(rng.randint(keys[a], keys[b]), a, b)
            if n <= 16:
                for first in range(len(keys)):
                    for last in range(first,len(keys)):
                        for target in range(keys[first], keys[last]+1):
                            one(target,first,last)
            else:
                for _ in range(n):
                    a, b = sorted(rng.choices(range(len(keys)), k=2))
                    one(rng.randint(keys[a], keys[b]), a, b)
            assert tree.splits <= n
            max_splits = max(max_splits, tree.splits)
            histories += 1
    print(dict(histories=histories, searches=calls, largest_probe_count=max_probes,
               largest_history_node_splits=max_splits))


if __name__ == '__main__':
    check()
