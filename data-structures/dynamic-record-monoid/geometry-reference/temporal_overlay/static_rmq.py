"""Static leftmost maximum, O(n) preprocessing/words and O(1) per query.

Only the key comparisons use the data's value type. All indexing, shape codes
and table operations use ordinary integers with O(log n) bits. Query indices
are inclusive. The result is an original item; the index is also available.
"""


class StaticRMQ:
    def __init__(self, items, key=None):
        self.items = list(items)
        n = len(self.items)
        if not n:
            return
        keys = self.items if key is None else [key(x) for x in self.items]
        left = [-1] * n
        right = [-1] * n
        stack = []
        for p in range(n):
            displaced = -1
            while stack and keys[p] > keys[stack[-1]]:
                displaced = stack.pop()
            if stack:
                right[stack[-1]] = p
            left[p] = displaced
            stack.append(p)
        # Enter a Cartesian vertex, then record it after each completed child.
        first = [-1] * n
        tour = []
        depth = []
        jobs = [(stack[0], 0, True)]
        while jobs:
            p, d, enter = jobs.pop()
            if enter:
                first[p] = len(tour)
            tour.append(p)
            depth.append(d)
            if enter:
                if right[p] >= 0:
                    jobs.extend(((p, d, False), (right[p], d + 1, True)))
                if left[p] >= 0:
                    jobs.extend(((p, d, False), (left[p], d + 1, True)))
        self.first = first
        self.tour = tour
        self.depth = depth

        # On a block, the +/-1 shape alone determines every range minimum.
        size = max(1, (len(tour).bit_length() - 1) // 2)
        self.block_size = size
        shapes = [None] * (1 << size)
        self.tables = []
        self.block_of = [0] * len(tour)
        self.offset_of = [0] * len(tour)
        bottom = []
        for start in range(0, len(tour), size):
            stop = min(len(tour), start + size)
            block = len(self.tables)
            for j in range(start, stop):
                self.block_of[j] = block
                self.offset_of[j] = j - start
            code = 0
            for j in range(start + 1, stop):
                code = (code << 1) | int(depth[j] > depth[j - 1])
            signature = (1 << (stop - start - 1)) | code
            table = shapes[signature]
            if table is None:
                table = self._shape_table(depth[start:stop])
                shapes[signature] = table
            self.tables.append(table)
            bottom.append(start + table[0][-1])
        sparse = [bottom]
        half = 1
        while 2 * half <= len(bottom):
            prev = sparse[-1]
            sparse.append([self._shallower(prev[i], prev[i + half])
                           for i in range(len(bottom) - 2 * half + 1)])
            half *= 2
        self.sparse = sparse

    @staticmethod
    def _shape_table(depths):
        rows = []
        for i in range(len(depths)):
            winner = i
            row = []
            for j in range(i, len(depths)):
                if depths[j] < depths[winner]:
                    winner = j
                row.append(winner)
            rows.append(row)
        return rows

    def _shallower(self, u, v):
        return u if self.depth[u] <= self.depth[v] else v

    def _in_block(self, block, left, right):
        return block * self.block_size + self.tables[block][left][right - left]

    def _lowest(self, left, right):
        size = self.block_size
        a, x = self.block_of[left], self.offset_of[left]
        b, y = self.block_of[right], self.offset_of[right]
        if a == b:
            return self._in_block(a, x, y)
        first = self._in_block(a, x, size - 1)
        last = self._in_block(b, 0, y)
        winner = self._shallower(first, last)
        count = b - a - 1
        if count:
            level = count.bit_length() - 1
            left_mid = self.sparse[level][a + 1]
            right_mid = self.sparse[level][b - (1 << level)]
            winner = self._shallower(winner, self._shallower(left_mid, right_mid))
        return winner

    def index(self, i, j):
        if i > j:
            return None
        if not 0 <= i <= j < len(self.items):
            raise IndexError((i, j))
        a, b = self.first[i], self.first[j]
        if a > b:
            a, b = b, a
        return self.tour[self._lowest(a, b)]

    def best(self, i, j):
        position = self.index(i, j)
        return None if position is None else self.items[position]
