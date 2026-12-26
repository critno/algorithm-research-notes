"""Check the two boundary records sufficient at the endpoints of an edit."""
import random
from test_episode import rows,trace,arcs,random_schedule

def check(n,sc):
    all_edges = sorted(set().union(*sc))
    full = rows(n,sc,set())
    deleted = set()
    calls = 0
    for e in all_edges:
        for missing in (deleted,deleted|{e}):
            slow = rows(n,sc,missing)
            for x in e:
                endpoints = []
                for t,row in enumerate(full):
                    w = row[x]
                    # Simulate a stack containing the deleted edges of w.
                    # Production would maintain it in left-endpoint order.
                    top = sorted(arcs(w)&missing)[-2:]
                    a,b = w[0],w[-1]
                    if top and top[-1][0]==x:
                        b = x
                        top.pop()
                    if top: a = top[-1][1]
                    assert (a,b)==(slow[t][x][0],slow[t][x][-1])
                    endpoints.append((a,b))
                got = []
                for t,event in enumerate(trace(full,x)):
                    if event is None:
                        got.append(None)
                    else:
                        join,s,(l,r) = event
                        a,b = endpoints[t+int(join)]
                        got.append(event if a<=l<r<=b else None)
                assert got==trace(slow,x)
                calls += 1
        deleted.add(e)
    return calls

if __name__=='__main__':
    rng = random.Random(3478)
    calls = 0
    for i in range(400):
        n = rng.randrange(3,13)
        calls += check(n,random_schedule(n,rng.randrange(8,29),rng))
    print('PASS sweep schedules=400 endpoint_traces='+str(calls))
