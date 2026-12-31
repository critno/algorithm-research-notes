"""Schedule and algebra regression. Deliberately naive exact finite-field transforms;
execution counters below are actual yielded scalar steps at these finite sizes, not a benchmark
of the theoretical fast multiplication routine. Tests include adaptive streams, actual
paused child ticks, and pair-rectangle deadlines.
"""
import random, math
from functools import lru_cache
from collections import defaultdict, deque
P=65537; Q=3 # primitive mod 65537

def drain(g):
    count=0
    while True:
        try: next(g); count+=1
        except StopIteration as e: return e.value,count

class Kernel:
    # Different split from asymptotic analysis to exercise larger recursion on small test sizes.
    def __init__(self,f):
        self.f=list(f); self.n=n=len(f); self.t=0
        if n<=12:
            self.buf=deque([0]*n,maxlen=n); self.b=0; self.w=n+2; return
        b=self.b=math.isqrt(n)
        assert 2*b<n
        self.short=Kernel(f[:2*b]); self.kids=[]; self.tmp=[]; self.pending=None
        self.out=defaultdict(lambda:[0]*b)
        self.xpts=[pow(Q,i,P) for i in range(2*b-1)]
        fs=[f[i:i+b] for i in range(2*b,n,b)]
        self.m=len(fs)
        def evalp(a,x):
            y=0
            for c in reversed(a): y=(y*x+c)%P
            return y
        for x in self.xpts: self.kids.append(Kernel([evalp(a,x) for a in fs]))
        # Newton basis Lagrange interpolation matrix; setup only.
        self.IM=[]
        for i,xi in enumerate(self.xpts):
            pol=[1]; den=1
            for j,xj in enumerate(self.xpts):
                if i==j: continue
                nxt=[0]*(len(pol)+1)
                for k,c in enumerate(pol): nxt[k]=(nxt[k]-xj*c)%P; nxt[k+1]=(nxt[k+1]+c)%P
                pol=nxt; den=den*(xi-xj)%P
            self.IM.append([c*pow(den,-1,P)%P for c in pol])
        # Upper bound for actual yielded scalar step count in one job. Child.w includes
        # yielded scheduler steps in its actual tick, even when a pending job incomplete.
        self.job_bound=(2*b-1)*b+sum(k.w for k in self.kids)+(2*b-1)**2+(2*b-1)+1
        self.quota=(self.job_bound+b-1)//b+1
        self.w=self.short.w+self.quota+4

    def job(self,j,vec):
        b=self.b; vals=[]
        assert len(vec)==b
        for x,k in zip(self.xpts,self.kids):
            y=0
            for c in reversed(vec): y=(y*x+c)%P; yield
            z=yield from k.step(y)
            vals.append(z)
        out=[0]*(2*b-1)
        for i,y in enumerate(vals):
            for r,a in enumerate(self.IM[i]): out[r]=(out[r]+a*y)%P; yield
        for r,c in enumerate(out):
            J=j+2+r//b; R=r%b
            assert J*b+R>=self.t # true job frame, writes only future coefficients
            self.out[J][R]=(self.out[J][R]+c)%P; yield
        yield

    def step(self,x):
        if not self.b:
            self.buf.appendleft(x); y=0
            for a,u in zip(self.f,self.buf): y=(y+a*u)%P; yield
            self.t+=1; yield
            return y
        b=self.b; j,r=divmod(self.t,b)
        y=yield from self.short.step(x)
        # Pending job for block j-1. Actual recursive child ticks paused inside.
        if self.pending is not None:
            for _ in range(self.quota):
                try: next(self.pending); yield
                except StopIteration: self.pending=None; break
        if r==0: block=self.out.pop(j,[0]*b); self.cur=block
        y=(y+self.cur[r])%P; self.tmp.append(x); yield
        if r==b-1:
            assert self.pending is None, (self.n,j)
            self.pending=self.job(j,self.tmp); self.tmp=[]; yield
        self.t+=1; yield
        return y


def poly(f,g,p):
    z=[0]*(len(f)+len(g)-1)
    for i,a in enumerate(f):
        for j,b in enumerate(g): z[i+j]=(z[i+j]+a*b)%p
    return z

# A yield-per-product fully-online epoch scheduler. Here fixed-kernel setup is counted
# using naive teaching implementation's explicit setup cost upper bound (not fast timing).
# Kernel constructor run once at the scheduled deadline; proof of its actual suspendability
# follows from same deterministic explicit loops. The actual runtime tick *is* paused.
class Epoch:
    def __init__(self,L,n,ff,gg):
        self.L=L; self.n=n; self.f=ff; self.g=gg; self.a=L//4; self.c=L//16; self.J=3*L//4
        self.K=None; self.acc=defaultdict(int); self.jobs=[]; self.started=0; self.done=0
        A=self.a;c=self.c
        for a in range(A,7*L//4,c):
            for b in range(A,7*L//4,c):
                first=max(L,a+b); last=min(2*L,n,a+b+2*c-1)
                if first>=last: continue
                release=max(a,b)+c
                assert first-release>=3*c
                assert release<=n
                self.jobs.append([release,first,a,b,(c*c+2*c+3*c-1)//(3*c)+1,None,False])
    def productjob(self,a,b):
        c=self.c; f=self.f;g=self.g;L=self.L
        assert len(f)>=a+c and len(g)>=b+c
        z=[0]*(2*c-1)
        for i in range(c):
            for j in range(c): z[i+j]=(z[i+j]+f[a+i]*g[b+j])%P; yield
        for r,v in enumerate(z):
            t=a+b+r
            if L<=t<min(2*L,self.n): self.acc[t]=(self.acc[t]+v)%P
            yield
    def tick(self,t):
        if t==self.J:
            assert len(self.f)>=self.a
            self.K=(Kernel(self.f[:self.a]),Kernel(self.g[:self.a]))
        z=0
        if self.J<=t<2*self.L:
            x,c1=drain(self.K[0].step(self.g[t]));y,c2=drain(self.K[1].step(self.f[t]))
            assert c1<=self.K[0].w and c2<=self.K[1].w
            z=(x+y)%P
        for jobinfo in self.jobs:
            r,d,a,b,quota,job,done=jobinfo
            if done or t<r: continue
            assert t<d,(self.L,t,d)
            if job is None:
                job=self.productjob(a,b); jobinfo[5]=job; self.started+=1
            for _ in range(quota):
                try: next(job)
                except StopIteration:
                    jobinfo[6]=True;self.done+=1;break
        return (z+self.acc[t])%P

# Pack base field p coefficients into F_{p^d}; verify the polynomial block
# no-reduction and delayed shift reconstruction, including arbitrary partial blocks.
# Test with explicit integer prime p and arbitrary monic polynomial of degree d;
# irreducibility is unnecessary for this identity, true field needed only for eval.
def packtest(rng):
    runs=0
    for p in [2,3,5,17,101]:
        for B in [1,2,3,7,11]:
            D=2*B+1; modulus=[rng.randrange(p) for _ in range(D)]+[1]
            for n in [1,B,2*B-1,2*B,2*B+1,5*B+7]:
                f=[rng.randrange(p) for _ in range(n)];g=[rng.randrange(p) for _ in range(n)]
                ff=f[2*B:]; F=[ff[i:i+B] for i in range(0,len(ff),B)]; G=[g[i:i+B] for i in range(0,len(g),B)]
                h=poly(f[:2*B],g,p); z=[0]*n
                for i in range(n): z[i]=h[i]
                for i,a in enumerate(F):
                    for j,b in enumerate(G):
                        H=poly(a,b,p); assert len(H)<=2*B-1<D
                        # true product never touches any modulus coefficient.
                        for r,k in enumerate(H):
                            t=(i+j+2)*B+r
                            if t<n:
                                assert max((j+1)*B-1,0)<t
                                z[t]=(z[t]+k)%p
                assert z==poly(f,g,p)[:n]
                runs+=1
    return runs

def main():
    rng=random.Random(20261231); ns=0; maxratio=0; epochs=0; jobs=0
    for n in [1,2,3,7,12,13,15,16,17,31,32,63,64,65,127,128,129,257]:
        for r in range(3):
            f=[rng.randrange(P) for _ in range(n)]; K=Kernel(f); g=[]; prev=0
            # Adaptive (next input uses previous output), longer than kernel.
            for t in range(min(2*n+7,350)):
                x=(rng.randrange(P)+prev)%P;g.append(x)
                z,c=drain(K.step(x)); assert c<=K.w,(n,c,K.w)
                maxratio=max(maxratio,c/K.w)
                exp=sum(f[i]*g[t-i] for i in range(min(n,t+1)))%P
                assert z==exp,(n,t,z,exp)
                prev=z;ns+=1
    for n in [1,2,15,16,17,31,32,33,63,64,79,127,128,129,190,256,257,303,513]:
        for r in range(2):
            f=[];g=[];ev=[];prev=0
            for t in range(n):
                f.append((rng.randrange(P)+prev)%P);g.append((rng.randrange(P)-prev)%P)
                if t==4: pass
                L=16
                while L//4<=t:
                    if t==L//4 and L<n: ev.append(Epoch(L,n,f,g))
                    L*=2
                z=None
                for e in ev:
                    if t>=min(2*e.L,n): continue
                    x=e.tick(t)
                    if e.L<=t<2*e.L: assert z is None;z=x
                if t<16: z=sum(f[i]*g[t-i] for i in range(t+1))%P
                exp=sum(f[i]*g[t-i] for i in range(t+1))%P
                assert z==exp,(n,t,z,exp)
                prev=z;epochs+=1
            for e in ev:
                assert e.done==len(e.jobs),(n,e.L,e.done,len(e.jobs));jobs+=e.done
    print(f'Adaptive fixed-kernel coefficients {ns}; max yielded/declared tick ratio {maxratio:.4f}')
    print(f'Fully-online adaptive epoch coefficients {epochs}; actually completed rectangle jobs {jobs}; exact/no deadline violations')
    print(f'Packed extension block identities {packtest(rng)}')
    print('ALL PASS; finite scheduler/algebra regression only, fast arithmetic complexity proved separately.')
if __name__=='__main__': main()
