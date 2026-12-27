"""Validate crossing ports, terminal words, actual cache migration and DP."""
from frontier import Frontier
from grid import migrate
from compact import Compact
from online import Online,LiteralTree,oracle
from random import Random
import sys

six = {'root': ((('x',5),6),('x',(5,6)),(4,5,6),3),
       'x': (((1,2),(3,4)),((1,2),(3,4)),(1,2,3,4),0)}
def shapes(v):
    a,b,c,d = v
    return (((a,b),c),d),(a,(b,(c,d)))
multiple = {'root':(*shapes('abcd'),(4,8,12,16),3)}
for i,j in enumerate('abcd'):
    vals = tuple(range(4*i+1,4*i+5))
    multiple[j] = (*shapes(vals),vals,0)

def test(full):
    rng = Random(297453)
    counts = dict(states=0,cached=0,adapter_sides=0,gates=0,ports=0,
                  point_fragments=0,pivot_scans=0,edits=0,queries=0)
    for case in range(1+(10 if full else 1)):
        if case==0:
            a = [None,None,3,1,6,2,5,4]
            tasks = six
        else:
            a = rng.sample(range(1,17),rng.choice([8,10,12,14]))
            tasks = multiple
        n = 1<<(len(a)-1).bit_length()
        k = {j:0 for j in tasks}
        switches = [j for j in tasks if tasks[j][0]!=tasks[j][1] for _ in range(n)]
        if case: rng.shuffle(switches)
        tables = None
        for step,job in enumerate([None]+switches):
            if job: k[job] += 1
            states = [a[:]]
            if case and step%6==4:
                i = rng.randrange(len(a))
                prev = a[i]
                a[i] = None
                states.append(a[:])
                a[i] = rng.choice([v for v in range(1,17) if v not in a and v!=prev])
                states.append(a[:])
                counts['edits'] += 1
            for state in states:
                g = Frontier(state,tasks,k)
                checks = (case==0 or (case==1 and (full or step<=7)))
                counts['states'] += 1
                counts['adapter_sides'] += g.adapters
                counts['gates'] += g.ops
                if checks:
                    counts['cached'] += 1
                    if tables is None:
                        tables = [Compact(n,2*g.tmax) for _ in range(2)]
                        old = [[set() for _ in g.schedule(c)] for c in (0,1)]
                for c in (0,1):
                    counts['ports'] += len(g.ports[c])
                    if checks:
                        s = g.schedule(c)
                        migrate(n,old[c],s,tables[c])
                        old[c] = s
                        counts['pivot_scans'] += len(g.pieces[c])
                    counts['point_fragments'] += g.inspect(c,tables[c] if checks else None)
                if None in state: continue
                obj = Online.__new__(Online)
                obj.dp,obj.a = LiteralTree,state
                obj.off,obj.C = {},{}
                for _,l,r,_ in reversed(g.boxes[1:]):
                    z = (l+r)//2
                    if z>=len(state): continue
                    w = obj.C[z] = g.words[z,0,g.m]
                    obj.off[w[-1]] = obj.fold(w[:-1],z)
                for i in range(len(state)):
                    for j in range(i,len(state)):
                        assert obj.query(i,j)==oracle(state,i,j,LiteralTree)
                        counts['queries'] += 1
    assert counts['gates']>0
    print('PASS frontier',' '.join('%s=%d'%p for p in counts.items()))

if __name__=='__main__': test('--full' in sys.argv)

