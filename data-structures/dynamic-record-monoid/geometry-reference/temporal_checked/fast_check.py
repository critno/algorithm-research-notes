"""Cross-check the hash-free solver against direct sums and physical snapshots."""
from fractions import Fraction
from random import Random
from fast_online import Online


def direct(a,l,r):
    h=a[l]; ans=0
    for i in range(l,r+1):
        h=max(h,a[i]); ans+=h
    return ans


def argmax(a,l,r):
    if l>r: return None
    p=max(range(l,r+1),key=lambda i:(a[i],-i))
    return a[p],p


def inspect(clock,history,tick,counts):
    n=clock.n
    phase=tick//clock.capacity*clock.capacity
    tags=[-1]*n
    first=True
    for i in range(clock.h-1,-1,-1):
        w=clock.windows[i]; b=1<<i
        start=(tick//b)*b
        previous=start-b if (tick-phase)&b else start
        current=history[start]; pre=history[previous]
        # Reconstruct exact native tags including no-op assignments using
        # genuinely declared singleton atoms; verify that omitted positions
        # have exactly the parent's frozen value.
        for atom in w.atoms:
            if atom.edited:
                assert atom.lo==atom.hi and current[atom.lo]==atom.h
                tags[atom.lo]=w.depth
            else:
                assert current[atom.lo:atom.hi+1]==pre[atom.lo:atom.hi+1]
                assert argmax(current,atom.lo,atom.hi)==(atom.h,atom.peak)
        sites=[]; at=w.physical.first
        while at is not None:
            sites.append(at)
            assert w.routes[at.p+1][w.depth] is at
            if 0<=at.p<n:
                assert current[at.p]==at.h
                if at.memo is not None: assert at.memo==direct(current,at.p,n-1)
            nxt=at.nextSite
            if nxt and nxt.p-at.p>1:
                assert at.right_gap.heightWinner==argmax(current,at.p+1,nxt.p-1)
            at=nxt
        step=max(1,len(sites)//6)
        for left in sites[::step]:
            for right in sites[::step]:
                if left.p>right.p: continue
                for incl_left,incl_right in ((True,True),(False,False),(True,False),(False,True)):
                    lo=left.p+int(not incl_left or left.p<0)
                    hi=right.p-int(not incl_right or right.p==n)
                    # Fast interface excludes an outside sentinel unconditionally.
                    assert w.rmq(left,right,incl_left,incl_right)==argmax(current,lo,hi)
                    assert w.tag(left,right,incl_left,incl_right)==(max(tags[lo:hi+1]) if lo<=hi else -1),(n,tick,left.p,right.p,lo,hi,tags,w.tag(left,right,incl_left,incl_right))
                    counts['raw']+=1
        counts['windows']+=1


def run(a,events,counts,deep=False):
    current=list(a); history=[current[:]]; c=Online(a)
    for t,(op,x,y) in enumerate(events):
        if op=='u': c.assign(x,y); current[x]=y
        else:
            got=c.query(x,y); want=direct(current,x,y)
            assert got==want,(a,events[:t+1],got,want)
            counts['q']+=1
        history.append(current[:]); counts['events']+=1
        if deep and (t%11==0 or t+1==len(events)): inspect(c,history,t,counts)
    c.close()
    assert all(not row for row in c.windows)


def main():
    counts={'events':0,'q':0,'raw':0,'windows':0}
    r=Random(704513)
    for n in (1,2,3,4,5,7,8,13,16,27,32,57,64,97,128,143):
        for mode in range(3):
            a=[r.randrange(-12,13) for _ in range(n)]
            events=[]
            for t in range(110):
                if r.randrange(10)<5:
                    p=r.randrange(n)
                    v=r.randrange(-12,13) if mode<2 else r.choice([-10**60,0,10**60])
                    events.append(('u',p,v))
                else:
                    l,h=sorted((r.randrange(n),r.randrange(n)))
                    events.append(('q',l,h))
            run(a,events,counts,mode==0 and n<=64)
    for copies,k in ((1,42),(2,25),(3,20)):
        left=[2*i for i in range(k,0,-1) for _ in range(copies)]
        a=left+[-5]+[2*i+1 for i in range(1,k+1)]
        n=len(a); half=(1<<(n-1).bit_length())//2
        starts=list(range(1,len(left))); r.shuffle(starts)
        events=[('q',0,n-1)]*(half-1)+[('u',len(left),-6)]
        events.extend(('q',l,n-1) for l in starts)
        events.extend(('q',r.choice(starts),n-1) for _ in range(half-len(starts)))
        run(a,events,counts)
    for m in (8,16,32):
        low=-10*m-10; a=[-4*i-1 for i in range(m)]+[low,1]*m
        events=[]
        for i in range(m):
            events.extend([('u',i,-4*i-2),('u',m+2*i+1,low),
                           ('q',i,len(a)-1),('q',(3*i)%m,len(a)-1)])
        for i in reversed(range(m)):
            events.extend([('u',m+2*i+1,2),('q',i,len(a)-1)])
        run(a,events,counts,True)
    for n in (19,43):
        a=[Fraction(i%2) for i in range(n)]; events=[]
        for k in range(66):
            p=(19*k+7)%n; v=Fraction(2*k+1,257) if k%3 else Fraction(1,2)
            events.extend([('u',p,v),('q',min(p,n-1-p),max(p,n-1-p))])
        run(a,events,counts,True)
    # The next request's positions and assigned height depend on the previous
    # returned answer, using a live Online rather than a predeclared sequence.
    n=73; a=[i%7-3 for i in range(n)]; c=Online(a); answer=0
    for k in range(400):
        p=(answer+17*k)%n; rbound=(3*answer+31*k+5)%n
        if k%3:
            l,h=sorted((p,rbound))
            answer=c.query(l,h)
            assert answer==direct(a,l,h)
            counts['q']+=1
        else:
            value=(answer//11+7*k)%101-50
            c.assign(p,value); a[p]=value
        counts['events']+=1
    c.close()
    print(counts)


if __name__=='__main__': main()
