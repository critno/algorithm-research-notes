"""Exhaustive local experiment for an entrance cut shared by two versions.
The test concerns a fixed seam and three consecutive nonempty value bands.
Only adjacent input pairs that remain in this same output E are eligible.
"""
from itertools import permutations,combinations

def record(L,R,lo,hi):
    cap = max([x for x in R if lo<x<=hi],default=0)
    w = []
    for x in L:
        if lo<x<=hi and (not w or x>w[-1]): w.append(x)
    return [x for x in w if x<cap]

def blocker(R,y,lo,hi):
    return next(x for x in R if lo<x<=hi and x>y)

def pieces(L,R,lo,mid,hi):
    def low(A):
        ans = 0
        for x in A:
            if mid<x<=hi: break
            if lo<x<=mid: ans = max(x,ans)
        return ans
    a,b = low(L),low(R)
    ed = record(L,R,lo,mid)
    return {(x,y) for x,y in zip(ed,ed[1:]) if x<b<y<=a}

def run(n):
    trials = pairs = conflicts = same = 0
    for a in permutations(range(1,n+1)):
        for g in range(1,n):
            L,R = a[:g][::-1],a[g:]
            w = record(L,R,0,n)
            if len(w)<2: continue
            exit_edges = set(zip(w,w[1:]))
            for i,j in combinations(range(1,n),2):
                trials += 1
                # ((D,A),B) and (D,(A,B))
                left = pieces(L,R,0,i,j) | pieces(L,R,0,j,n)
                right = pieces(L,R,i,j,n) | pieces(L,R,0,i,n)
                for lo,hi in [(0,i),(i,j),(j,n)]:
                    v = record(L,R,lo,hi)
                    cand = set(zip(v,v[1:])) & exit_edges
                    for x,y in cand:
                        e = x,y
                        pairs += 1
                        conflicts += (e in left)!=(e in right)
                        forced = e in left or e in right
                        if blocker(R,x,lo,hi)==blocker(R,y,lo,hi):
                            same += 1
                            assert not forced
                        # Independent check: an extra break on a surviving
                        # pair means only its farther blocker was replaced.
                        def changed(midpoints):
                            a0,b0 = blocker(R,x,lo,hi),blocker(R,y,lo,hi)
                            for low,high in midpoints:
                                a1,b1 = blocker(R,x,low,high),blocker(R,y,low,high)
                                if a0==a1 and b0!=b1: return True
                                a0,b0 = a1,b1
                            return False
                        seq0 = ([(0,j)] if hi<=j else [])+[(0,n)]
                        seq1 = ([(i,n)] if lo>=i else [])+[(0,n)]
                        assert changed(seq0)==(e in left)
                        assert changed(seq1)==(e in right)
    print(f'PASS local n={n} eligible_seam_partitions={trials} retained_pairs={pairs} disagree_before={conflicts} shared_blocker_pairs={same}')
    assert conflicts>0
if __name__=='__main__':
    run(6)
    run(7)
