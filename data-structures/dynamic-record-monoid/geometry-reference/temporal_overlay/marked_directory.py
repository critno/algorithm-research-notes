"""Insertion-only marked predecessor in amortized O(1) word-RAM operations.

ADD gets its predecessor by handle. SPLIT marks an old item. FIND gets a
marked item preceding, or equal to, its argument. Items have no global integer
order codes. Two levels of word-packed local permutations hold O(log n) items
per top block; the top-level partition maintains a pointer to its first mark.
Append-only lifetime, no individual deletion. The word size is Theta(log n).
"""
from dataclasses import dataclass
from math import isqrt


@dataclass(eq=False, slots=True)
class Item:
    payload: object
    marked: bool = False
    owner: object = None
    slot: int = 0


@dataclass(eq=False, slots=True)
class Group:
    first: object
    last: object
    size: int


class Packed:
    __slots__ = ('encoding', 'members', 'order', 'marks', 'marked', 'owner',
                 'slot', 'previous', 'following', 'group')

    def __init__(self, encoding, ordered=()):
        self.encoding = encoding
        self.members = []
        self.order = self.marks = 0
        self.owner = self.previous = self.following = self.group = None
        self.slot = 0
        self.marked = False
        for member in ordered:
            self.insert(len(self.members), member)

    def insert(self, rank, member):
        e = self.encoding
        slot = len(self.members)
        self.members.append(member)
        member.slot, member.owner = slot, self
        shift = rank * e.width
        low = (1 << shift) - 1
        self.order = ((self.order & ~low) << e.width) | (slot << shift) | (self.order & low)
        low = (1 << rank) - 1
        self.marks = ((self.marks & ~low) << 1) | (int(member.marked) << rank) | (self.marks & low)
        self.marked = bool(self.marks)

    def rank(self, member):
        # All field high bits are clear in x. Per-lane subtraction from the
        # guard-bit-set field tests zero independently, with no cross-lane borrow.
        e = self.encoding
        x = self.order ^ (member.slot * e.lows)
        zeros = e.guards & ~((x | e.guards) - e.lows)
        # Slot zero also matches unused lanes. Those all follow its real slot.
        high = (zeros & -zeros).bit_length()-1
        assert high >= 0
        return e.lane_of_bit[high]

    def at(self, rank):
        e = self.encoding
        slot = (self.order >> (rank * e.width)) & e.digit
        return self.members[slot]

    def assign_mark(self, member):
        bit = 1 << self.rank(member)
        if member.marked:
            self.marks |= bit
        else:
            self.marks &= ~bit
        self.marked = bool(self.marks)

    def preceding(self, member, include):
        limit = self.rank(member) + int(include)
        bits = self.marks & ((1 << limit) - 1)
        return self.at(bits.bit_length()-1) if bits else None

    def last_mark(self):
        assert self.marks
        return self.at(self.marks.bit_length()-1)

    def split(self, preserve_marks=False):
        e = self.encoding
        assert len(self.members) == 2*e.span+1
        members = [self.at(i) for i in range(len(self.members))]
        left, right = members[:e.span], members[e.span:]
        keep_right = bool(preserve_marks and self.marks and
                          not (self.marks & ((1 << e.span)-1)))
        old_members, new_members = (right,left) if keep_right else (left,right)
        self.members = []
        self.order = self.marks = 0
        for child in old_members:
            self.insert(len(self.members), child)
        new = Packed(e,new_members)
        return (new,self) if keep_right else (self,new)


class Encoding:
    def __init__(self, phase_capacity):
        word = max(4,(2*phase_capacity).bit_length())
        self.span = max(2, isqrt(word))
        slots = 2*self.span+1
        self.width = (slots-1).bit_length()+1
        self.digit = (1 << (self.width-1))-1
        self.lows = sum(1 << (i*self.width) for i in range(slots))
        self.guards = self.lows << (self.width-1)
        self.lane_of_bit = [slot for slot in range(slots)
                            for _ in range(self.width)]


class MarkedDirectory:
    """Use one shared Encoding per phase, even in very small windows."""
    def __init__(self, encoding, floor_payload=None):
        self.encoding = encoding
        self.first = Item(floor_payload,True)
        self.first_mid = Packed(encoding,[Packed(encoding,[self.first])])
        self.first_mid.group = Group(self.first_mid,self.first_mid,1)
        self.relabelled = self.micro_splits = self.mid_splits = 0

    @staticmethod
    def _insert_mid_after(previous, new):
        # New is initially treated as unmarked, even when its packed subentries
        # already carry marks. Its group is refined by _activate if necessary.
        new.previous, new.following = previous, previous.following
        if new.following is not None:
            new.following.previous = new
        previous.following = new
        group = new.group = previous.group
        group.size += 1
        if group.last is previous:
            group.last = new

    def _activate(self, mid):
        """Split its old group at mid, changing each pointer on the smaller side."""
        group = mid.group
        assert group.first is not mid and mid.marked
        before, after = mid.previous, mid
        count = 1
        while before is not group.first and after is not group.last:
            before, after = before.previous, after.following
            count += 1
        self.relabelled += count
        if before is group.first:
            # The prefix is the smaller side. Keep the old record for the suffix.
            new = Group(group.first, mid.previous, count)
            group.first, group.size = mid, group.size-count
        else:
            new = Group(mid, group.last, count)
            group.last, group.size = mid.previous, group.size-count
        item = new.first
        for _ in range(count):
            item.group = new
            item = item.following

    def add_after(self, previous, payload=None):
        new = Item(payload)
        micro = previous.owner
        mid = micro.owner
        micro.insert(micro.rank(previous)+1, new)
        if len(micro.members) <= 2*self.encoding.span:
            return new
        self.micro_splits += 1
        left, right = micro.split()
        assert left is micro
        mid.assign_mark(left)
        mid.insert(mid.rank(left)+1,right)
        if len(mid.members) <= 2*self.encoding.span:
            return new
        self.mid_splits += 1
        left, right = mid.split(preserve_marks=True)
        if left is mid:
            self._insert_mid_after(left,right)
            if right.marked:
                self._activate(right)
        else:
            # The old mid stays on the right, lest its only markers disappear.
            assert not left.marked and mid.marked and mid.previous is not None
            self._insert_mid_after(mid.previous,left)
        return new

    def mark(self, item):
        if item.marked:
            return
        micro, mid = item.owner, item.owner.owner
        old_micro_mark, old_mid_mark = micro.marked, mid.marked
        item.marked = True
        micro.assign_mark(item)
        if not old_micro_mark:
            mid.assign_mark(micro)
        if not old_mid_mark:
            self._activate(mid)

    @staticmethod
    def find(item):
        micro, mid = item.owner, item.owner.owner
        result = micro.preceding(item,True)
        if result is not None:
            return result
        block = mid.preceding(micro,False)
        if block is None:
            # We need a marked mid strictly before this one, even if mid itself
            # has marks lying to the right of the query. The floor is permanent.
            block = mid.previous.group.first.last_mark()
        return block.last_mark()

    def close(self):
        """Release an expired whole directory in O(number of real items)."""
        mid = self.first_mid
        self.first = self.first_mid = None
        while mid is not None:
            following = mid.following
            for micro in mid.members:
                for item in micro.members:
                    item.owner = item.payload = None
                micro.members.clear()
                micro.owner = None
            mid.members.clear()
            mid.previous = mid.following = mid.group = None
            mid = following


def check():
    from random import Random
    from bisect import bisect_right, insort
    rng = Random(117261)
    histories = queries = relabels = micros = mids = right_retentions = 0
    for n in (1, 8, 32, 257, 1024, 8192):
        e = Encoding(n)
        for order_type in range(7):
            d = MarkedDirectory(e,-1)
            values = list(range(n))
            if order_type == 0:
                pass
            elif order_type == 1:
                values.reverse()
            elif order_type == 2:
                values.sort(key=lambda i:(i%5,i))
            else:
                rng.shuffle(values)
            keys, marks = [-1], [-1]
            mapping = {-1:d.first}
            for i in values:
                previous = keys[bisect_right(keys,i)-1]
                old_mid = mapping[previous].owner.owner
                old_prev = old_mid.previous
                obj = d.add_after(mapping[previous],i)
                if old_mid.previous is not old_prev:
                    right_retentions += 1
                mapping[i] = obj
                insort(keys,i)
                if order_type < 3 and i%9==4 or order_type >= 3 and rng.randrange(4)==0:
                    mark = keys[rng.randrange(len(keys))] if order_type >= 3 else i
                    if not mapping[mark].marked:
                        insort(marks,mark)
                    d.mark(mapping[mark])
                for _ in range(3):
                    q = rng.choice(keys)
                    assert d.find(mapping[q]).payload == marks[bisect_right(marks,q)-1]
                    queries += 1
            for q in keys:
                assert d.find(mapping[q]).payload == marks[bisect_right(marks,q)-1]
                queries += 1
            histories += 1
            relabels += d.relabelled
            micros += d.micro_splits
            mids += d.mid_splits
            d.close()
            assert all(obj.owner is None for obj in mapping.values())
    print(dict(histories=histories,queries=queries,micro_splits=micros,mid_splits=mids,
               small_side_relabels=relabels,retained_right_at_insert=right_retentions))


if __name__ == '__main__':
    check()
