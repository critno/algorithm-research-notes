"""Finite checks for the two-way merge construction. Python 3.10+, no packages.

This is a test harness, not the mincut algorithm. The root is vertex 0.
Run without -O so that Python evaluates all assertions.
"""

from itertools import product


def build(n, edges, b):
    """Construct the actual weighted auxiliary graph, splitting arcs as needed."""
    assert b > 0
    incoming = [[] for _ in range(n)]
    for u, v, w in edges:
        if u != v and v != 0 and w > 0:
            incoming[v].append((u, min(w, b)))
    degree = [sum(w for u, w in row) for row in incoming]
    if min(degree[1:]) < b:
        return None
    owner = list(range(n))
    arcs = []
    for v in range(1, n):
        def new():
            owner.append(v)
            return len(owner) - 1

        p = (degree[v] + b - 1) // b
        nodes = [new() for _ in range(p)] if p > 1 else [v]
        i, room = 0, b
        for u, w in incoming[v]:
            while w:
                if room == 0:
                    i, room = i + 1, b
                z = min(room, w)
                arcs.append((u, nodes[i], 2 * z))
                room -= z
                w -= z
        assert i == p - 1
        if room:
            assert nodes[-1] != v
            arcs.append((v, nodes[-1], 2 * room))
        while len(nodes) > 1:
            new_nodes = []
            for i in range(0, len(nodes) - 1, 2):
                a, c = nodes[i:i + 2]
                d, e = new(), new()
                out = v if len(nodes) == 2 else new()
                for x, y in ((a, d), (a, e), (c, d), (c, e), (d, out), (e, out)):
                    arcs.append((x, y, b))
                new_nodes.append(out)
            if len(nodes) % 2:
                new_nodes.append(nodes[-1])
            nodes = new_nodes
        assert nodes == [v]

    q = n - 1
    m = sum(map(len, incoming))
    total = sum(degree)
    extra = sum((d - 1) // b for d in degree[1:])
    assert len(owner) - 1 == q + 4 * extra <= 4 * m - 3 * q
    assert len(arcs) <= 8 * m
    indeg = [0] * len(owner)
    for u, v, w in arcs:
        assert u != v and v and w > 0
        indeg[v] += w
    assert indeg == [0] + [2 * b] * (len(owner) - 1)
    assert sum(indeg) <= 10 * total
    return owner, arcs


def incoming_value(mask, edges):
    return sum(w for u, v, w in edges if mask >> v & 1 and not mask >> u & 1)


def global_test(n, edges, b):
    """Enumerate cuts only in tiny test graphs; check the undirected test independently."""
    values = {s: incoming_value(s, edges) for s in range(2, 1 << n, 2)}
    opt = min(values.values())
    result = build(n, edges, b)
    if result is None:
        assert min(values[1 << v] for v in range(1, n)) < b
        return 0
    owner, arcs = result
    k = 2 * b
    # Independently form the unweighted undirected multigraph without the root.
    undirected = [(u, v) for u, v, w in arcs if u and v for _ in range(w)]
    for s in values:
        lift = sum(1 << u for u, v in enumerate(owner) if s >> v & 1)
        capped = [(u, v, min(w, b)) for u, v, w in edges]
        assert incoming_value(lift, arcs) == 2 * incoming_value(s, capped)

    packing_impossible = False
    lifted_opt = float("inf")
    count = 0
    for mask in range(2, 1 << len(owner), 2):
        count += 1
        z = incoming_value(mask, arcs)
        s = mask & ((1 << n) - 1)
        lifted_opt = min(lifted_opt, z)
        inside = sum(1 for u, v in undirected if mask >> u & 1 and mask >> v & 1)
        assert inside + z == k * mask.bit_count()
        violated = inside > k * (mask.bit_count() - 1)
        assert violated == (z < k)
        if violated:
            assert s and 2 * values[s] <= z
            packing_impossible = True
    assert lifted_opt == min(k, 2 * opt)
    assert packing_impossible == (opt < b)
    return count


def local_test(p, b):
    """Check all load profiles on p ports against every internal side assignment.

    Vertices 0 and 2 are exterior and interior input pins, 1 is the gadget output.
    A full-size fake second head is built and ignored; only edges with owner 1
    are tested. Interior input pins are always on the same side as output 1.
    """
    profiles = assignments = 0
    last_sizes = [b] if p == 1 else range(1, b + 1)
    for last in last_sizes:
        sizes = [b] * (p - 1) + [last]
        for ext in product(*(range(s + 1) for s in sizes)):
            inputs = [(0, 2, b)]
            for x, s in zip(ext, sizes):
                inputs.extend(((0, 1, x), (2, 1, s - x)))
            owner, arcs = build(3, inputs, b)
            local = [(u, v, w) for u, v, w in arcs if owner[v] == 1]
            assert all(owner[j] == 1 for j in range(3, len(owner)))
            profiles += 1
            best = float("inf")
            for aux in range(1 << (len(owner) - 3)):
                mask = aux << 3
                best = min(best, incoming_value(mask | 6, local))
                assignments += 1
                if aux:
                    assert incoming_value(mask, local) >= 2 * b
                    assignments += 1
            assert best == 2 * min(b, sum(ext))
    return profiles, assignments


def main():
    if not __debug__:
        raise RuntimeError("Run Python without -O")
    graphs = early = lifted_cuts = 0
    # Two original nonroot vertices. Every capacity from 0 to b+1 on each
    # permitted ordered pair, including weights that exceed the truncation.
    for b in range(1, 5):
        pairs = [(0, 1), (2, 1), (0, 2), (1, 2)]
        for weights in product(range(b + 2), repeat=len(pairs)):
            edges = [(u, v, w) for (u, v), w in zip(pairs, weights)]
            checked = global_test(3, edges, b)
            graphs += 1
            early += (checked == 0)
            lifted_cuts += checked
    # Three nonroot vertices, all 0/1 inputs with at most two inputs per head.
    pairs = [(u, v) for v in range(1, 4) for u in range(4) if u != v]
    for weights in product(range(2), repeat=len(pairs)):
        if any(sum(weights[i:i+3]) > 2 for i in (0, 3, 6)):
            continue
        edges = [(u, v, w) for (u, v), w in zip(pairs, weights)]
        checked = global_test(4, edges, 1)
        graphs += 1
        early += (checked == 0)
        lifted_cuts += checked
    print(f"graphs={graphs} singleton_exits={early} lifted_cuts={lifted_cuts}")
    profiles = assignments = 0
    for p in range(1, 5):
        for b in range(1, 4):
            a, c = local_test(p, b)
            profiles += a
            assignments += c
    print(f"port_profiles={profiles} local_assignments={assignments}")
    print("All projection, size, indegree, and forest-density checks passed.")


if __name__ == "__main__":
    main()
