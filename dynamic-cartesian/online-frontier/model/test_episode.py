"""Independent set-of-edges oracle. Checks every demanded cache slot."""
from episode import Star,repair
from compact import Compact
from operator import add
from itertools import product
import random,sys

def arcs(w):
    return set(zip(w,w[1:]))

def rows(n,schedule,missing):
    ans = []
    for edges in schedule:
        succ = dict(edges-missing)
        heads = set(range(n))-set(succ.values())
        row = [None]*n
        for h in heads:
            a = [h]
            while a[-1] in succ:
                a.append(succ[a[-1]])
            w = tuple(a)
            for x in w:
                row[x] = w
        assert all(row)
        ans.append(row)
    return ans

def trace(wires,x):
    data = []
    for old,new in zip(wires,wires[1:]):
        a,b = old[x],new[x]
        if a==b:
            data.append(None)
            continue
        join = len(a)<len(b)
        small,big = (a,b) if join else (b,a)
        if small[0]==big[0]:
            k,s = len(small),1
            assert small == big[:k]
        else:
            k,s = len(big)-len(small),0
            assert small == big[k:]
        data.append((join,s,big[k-1:k+1]))
    return data

def verify(wires,table,weights):
    n = len(weights)
    stars = []
    for x in range(n):
        a = Star(trace(wires,x))
        stars.append(a)
        # Rebuild maximal encounters without using the stack algorithm.
        actual = {}
        for y in range(n):
            if y==x: continue
            start = None
            for t,row in enumerate(wires):
                if y in row[x]:
                    if start is None: start=t
                elif start is not None:
                    actual.setdefault((int(y>x),start,t),[]).append(y)
                    start = None
        for tree in a.tree:
            for g in tree.groups:
                word = actual.pop((g.side,g.b,g.d))
                value = sum((weights[y] for y in word),())
                assert table[g.read()] == value,(x,g,word,g.read(),table[g.read()],value)
        assert not actual
    return stars

def check(n,schedule,rng):
    edges = set().union(*schedule)
    missing = set(edges)
    a = rows(n,schedule,missing)
    cache = Compact(n,len(schedule)-1)
    val = [(i,) for i in range(n)]
    stars = verify(a,cache,val)
    order = sorted(edges,reverse=True)
    undo = list(reversed(order))
    # Include non-sweep orders. The oracle rebuilds trace data explicitly.
    again = list(order)
    rng.shuffle(again)
    for step,e in enumerate(order+undo+again):
        u,v = e
        before = [stars[u],stars[v]]
        adding = e in missing
        missing.symmetric_difference_update([e])
        a = rows(n,schedule,missing)
        after = [Star(trace(a,x)) for x in e]
        repair(cache,u,v,before,after,val,(),add,adding)
        stars = verify(a,cache,val)
        x = rng.randrange(n)
        val[x] = (n+step,)
        stars[x].publish(cache,val[x],(),add)
        stars = verify(a,cache,val)
    return 3*len(edges)

def random_schedule(n,k,rng):
    chains = [(i,) for i in range(n)]
    states = [set()]
    for _ in range(k):
        pairs = [(a,b) for a in chains for b in chains if a[-1]<b[0]]
        cuts = [a for a in chains if len(a)>1]
        if pairs and (not cuts or rng.randrange(3)):
            a,b = rng.choice(pairs)
            chains.remove(a)
            chains.remove(b)
            chains.append(a+b)
        elif cuts:
            a = rng.choice(cuts)
            chains.remove(a)
            t = rng.randrange(1,len(a))
            chains.extend([a[:t],a[t:]])
        states.append(set().union(*(arcs(w) for w in chains)))
    return states+states[-2::-1]

def run(count):
    rng = random.Random(49107)
    edits = ex = 0
    for gaps in product(range(3),repeat=5):
        a = [set()]
        for i in gaps:
            a.append(a[-1]^{(i,i+1)})
        edits += check(4,a+a[-2::-1],rng)
        ex += 1
    for _ in range(count):
        n = rng.randint(3,11)
        edits += check(n,random_schedule(n,rng.randint(5,25),rng),rng)
    print(f'PASS episode schedules_exhaustive={ex} schedules_random={count} edge_edits={edits} weight_edits={edits}')
if __name__=='__main__':
    run(int(sys.argv[1]) if len(sys.argv)>1 else 120)
