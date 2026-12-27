import random
class Counter:
    def __init__(self):
        self.b=[]; self.merges=[0]*64; self.pushes=0
    def push(self,x):
        self.pushes+=1; self.b.append((1,x,None,None)); h=0
        while True:
            n=1<<h
            ids=[j for j,b in enumerate(self.b) if b[0]==n]
            if len(ids)<4: break
            assert ids==list(range(ids[0],ids[0]+4))
            j=ids[0]; a,c=self.b[j:j+2]
            self.b[j:j+2]=[(2*n,a[1]+c[1],a,c)]
            self.merges[h]+=1;h+=1
    def pop(self):
        while self.b[-1][0]>1:
            _,_,a,c=self.b.pop();self.b.extend((a,c))
        return self.b.pop()[1]
    def check(self,s):
        assert ''.join(b[1] for b in self.b)==s
        sizes=[b[0] for b in self.b]
        assert sizes==sorted(sizes,reverse=True)
        assert all(sizes.count(x)<=3 for x in set(sizes))
        v=self.pushes
        for a in self.merges:
            assert 2*a<=v,(a,v)
            v=a
rng=random.Random(20261227)
c=Counter();s=''
for t in range(30000):
    if not s or rng.random()<.53:
        x=rng.choice('01');c.push(x);s+=x
    else:
        assert c.pop()==s[-1];s=s[:-1]
    c.check(s)
# Repeatedly toggle base-power boundaries and adversarial long pop/push sweeps.
for i in range(100):
    for j in range(150):
        x=rng.choice('01');c.push(x);s+=x;c.check(s)
    for j in range(150):
        assert c.pop()==s[-1];s=s[:-1];c.check(s)
print('PASS 60000 stack operations and merge bounds',c.pushes,sum(c.merges))
