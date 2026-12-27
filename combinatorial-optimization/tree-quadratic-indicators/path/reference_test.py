import math, random, bisect, itertools, time
INF=float('inf')
TOL=1e-9

# p=(quadratic coefficient in convention a*x*x/2, linear, constant).
def val(p,x):
    return (.5*p[0]*x+p[1])*x+p[2]
def der(p,x): return p[0]*x+p[1]
# K=(A,B,E,G,L,D) representing -A*t*t/2+B*t*y+E*t+G*y*y/2+L*y+D.
def comp(k1,k2):
    a,b,e,g,l,d=k1; aa,bb,ee,gg,ll,dd=k2
    den=aa-g
    assert den>0
    v=l+ee
    return (a-b*b/den,b*bb/den,e+b*v/den,gg+bb*bb/den,ll+bb*v/den,d+dd+v*v/(2*den))
def trans(p,K):
    if K is None: return p
    a,b,e,g,l,d=K
    h,k,c=p; den=a-h
    assert den>0, (den,p,K)
    v=e+k
    return (g+b*b/den,l+b*v/den,d+c+v*v/(2*den))
def restricted(p,I,K,y):
    a,b,e,g,l,d=K; h,k,c=p; A=a-h
    x=(b*y+e+k)/A
    x=min(max(x,I[0]),I[1])
    return .5*g*y*y+l*y+d+c+(b*y+e+k)*x-.5*A*x*x

def root_poly(p,q):
    # q-p crosses from negative to positive, for a stable adjacent pair.
    a=.5*(q[0]-p[0]); b=q[1]-p[1]; c=q[2]-p[2]
    if abs(a)<1e-15*(1+abs(b)+abs(c)):
        assert b>0, ('not adjacent linear',p,q)
        return -c/b
    D=b*b-4*a*c
    assert D>0, ('not adjacent quad',p,q,D)
    s=math.sqrt(D)
    # positive derivative root = (-b+s)/(2a), choose stable expression.
    if b>0 and abs(-b+s)<.1*(abs(b)+s):
        return -2*c/(b+s)
    return (-b+s)/(2*a)

def cross_restricted(p,I,q,J,K):
    # Numeric bisection only for this prototype; exact algorithm checks analytic roots of 3x3 pieces.
    def dfn(y): return restricted(q,J,K,y)-restricted(p,I,K,y)
    lo=-1.; hi=1.
    for i in range(120):
        if dfn(lo)<0: break
        lo*=2
    else: raise AssertionError(('lo',p,I,q,J,K))
    for i in range(120):
        if dfn(hi)>0: break
        hi*=2
    else: raise AssertionError(('hi',p,I,q,J,K))
    for i in range(64):
        mid=(lo+hi)*.5
        if dfn(mid)<0: lo=mid
        else: hi=mid
    return (lo+hi)*.5

def level_range(diag,w,c,lam):
    n=len(diag); K={}
    for s in range(n):
        k=None
        for v in range(s+1,n+1):
            z=v-1
            w0=w[z] if z else 1.
            step=(diag[z]/w0**2,1/w0,-c[z]/w0,0.,0.,-lam[z])
            k=step if k is None else comp(k,step)
            K[s,v]=k
    return K

def brute(diag,w,c,lam):
    # all supports; independent contiguous blocks, Thomas elimination
    n=len(diag); best=INF
    for mask in range(1<<n):
        v=sum(lam[j] for j in range(n) if mask>>j&1)
        j=0
        while j<n:
            if not(mask>>j&1): j+=1; continue
            k=j
            while k<n and mask>>k&1:k+=1
            ds=diag[j:k]; bs=c[j:k]
            for t in range(1,k-j):
                f=-w[j+t]/ds[t-1]
                ds[t]-=f*(-w[j+t]); bs[t]-=f*bs[t-1]
            xx=[0.]*(k-j)
            xx[-1]=bs[-1]/ds[-1]
            for t in range(k-j-2,-1,-1): xx[t]=(bs[t]+w[j+t+1]*xx[t+1])/ds[t]
            v-=.5*sum(c[j+t]*xx[t] for t in range(k-j))
            j=k
        best=min(best,v)
    return best

def direct(diag,w,c,lam, x=0.):
    # Full polynomial family, no pruning: only used on small examples.
    vals=[(0.,0.,0.)]
    for v in range(len(diag)):
        old=max(val(p,0.) for p in vals) if v==0 else max(val(p,0.) for p in vals)
        w0=w[v] if v else 1.
        K=(diag[v]/w0**2,1/w0,-c[v]/w0,0.,0.,-lam[v])
        vals=[trans(p,K) for p in vals]
        if lam[v]>=0: vals.append((0.,0.,old))
    return -max(val(p,x) for p in vals)

def kinetic(diag,w,c,lam,check_all=False):
    n=len(diag); Ks=level_range(diag,w,c,lam)
    records={}; iid=0
    def create(p,t):
        nonlocal iid
        i=iid;iid+=1
        records[i]=(p,t)
        return i
    def q(i,t):
        p,s=records[i];return trans(p,Ks.get((s,t)))
    seq=[create((0.,0.,0.),0)]
    # prior snapshot bounds: true stable active intervals.
    snap={0:{seq[0]:(-INF,INF)}}
    cert={} # triple -> (scheduled_stage, snapshot); invalidated on adjacency changes
    snapshots=[list(seq)]
    event_count=0
    def triplets(seq): return set(zip(seq,seq[1:],seq[2:]))
    def newcert(T,s,now):
        p,I=q(T[0],s),snap[s][T[0]]
        b,J=q(T[1],s),snap[s][T[1]]
        r,R=q(T[2],s),snap[s][T[2]]
        def fail(v):
            K=Ks[s,v]
            L=cross_restricted(p,I,b,J,K)
            U=cross_restricted(b,J,r,R,K)
            return L>=U-1e-9*(1+abs(L)+abs(U))
        lo=max(s+1,now);hi=n+1
        while lo<hi:
            mid=(lo+hi)//2
            if fail(mid): hi=mid
            else: lo=mid+1
        # Verify the monotonic deadline predicate against all stages for small test instances.
        if check_all:
            ans=[v for v in range(max(s+1,now),n+1) if fail(v)]
            assert (ans[0] if ans else n+1)==lo, ('nonmonotone',T,s,ans,lo)
            assert ans==list(range(lo,n+1)),('nonmonotone suffix',T,s,ans)
        cert[T]=(lo,s)
    def update(old,s,now):
        new=triplets(seq)
        for t in list(cert):
            if t not in new: del cert[t]
        for t in new-old: newcert(t,s,now)
    def bounds(seq,t):
        br=[-INF]
        for i,j in zip(seq,seq[1:]):
            br.append(root_poly(q(i,t),q(j,t)))
        br.append(INF)
        assert all(br[k]<br[k+1]+1e-9 for k in range(len(br)-1)),('bad break order',t,seq,br)
        return br
    def query(seq,br,t,y):
        j=max(0,min(len(seq)-1,bisect.bisect_right(br,y)-1))
        return q(seq[j],t)
    max_err=0
    allpolys=[(0.,0.,0.)]
    for v in range(1,n+1):
        # insertion constant from previous DP at zero
        prev=seq[:]; bp=[snap[v-1][i][0] for i in prev]+[INF]
        h=val(query(prev,bp,v-1,0.),0.)
        # only old retained identities are present during the event cleanup
        while True:
            due=[T for T,(deadline,s) in cert.items() if deadline<=v]
            if not due:break
            T=due[0];old=triplets(seq)
            assert T in old
            seq.remove(T[1]);event_count+=1
            update(old,v-1,v)
        br=bounds(seq,v)
        # Check current pre-insertion upper envelope against transformed full polynomial brute.
        if check_all:
            oldall=[trans(p,Ks[v-1,v]) for p in allpolys]
            probes=[-100.,-10.,-1.,0.,1.,10.,100.]
            for L,R in zip(br,br[1:]):
                if math.isfinite(L) and math.isfinite(R): probes += [(L+R)/2,L,R]
            for y in probes:
                a=val(query(seq,br,v,y),y);b=max(val(p,y) for p in oldall)
                assert abs(a-b)<1e-7*(1+abs(a)+abs(b)), ('preinsert mismatch',v,y,a,b,seq,br)
            allpolys=oldall
        # Find exact sublevel interval of envelope from active pieces (test code scans).
        L=INF;R=-INF
        if lam[v-1]>=0:
            for j,i in enumerate(seq):
                a,b,d=q(i,v)
                assert a>0
                D=b*b-2*a*(d-h)
                if D<=1e-12*(1+abs(b*b)+abs(2*a*(d-h))): continue
                lo=(-b-math.sqrt(D))/a; hi=(-b+math.sqrt(D))/a
                ll=max(lo,br[j]);rr=min(hi,br[j+1])
                if ll<rr-1e-10*(1+abs(ll)+abs(rr)):
                    L=min(L,ll);R=max(R,rr)
            if check_all: allpolys.append((0.,0.,h))
        old=triplets(seq)
        if L<R:
            ns=[];inserted=False
            for j,i in enumerate(seq):
                lo,hi=br[j],br[j+1]
                if hi<=L or lo>=R:
                    if lo>=R and not inserted:
                        ns.append(create((0.,0.,h),v));inserted=True
                    ns.append(i);continue
                if lo<L:
                    ns.append(create(q(i,v),v))
                if not inserted:
                    ns.append(create((0.,0.,h),v));inserted=True
                if hi>R:
                    ns.append(create(q(i,v),v))
            assert inserted
            seq=ns
        br=bounds(seq,v)
        # use tiny tolerance only in reference checking, not algorithm theorem
        assert all(br[k]<br[k+1]+1e-8*(1+abs(br[k])+abs(br[k+1])) for k in range(1,len(br)-2))
        snap[v]={i:(br[j],br[j+1]) for j,i in enumerate(seq)}
        update(old,v,v+1)
        snapshots.append(list(seq))
        if check_all:
            probes=[-100.,-10.,-1.,0.,1.,10.,100.]
            for L,R in zip(br,br[1:]):
                if math.isfinite(L) and math.isfinite(R): probes += [(L+R)/2,L,R]
            for y in probes:
                a=val(query(seq,br,v,y),y);b=max(val(p,y) for p in allpolys)
                err=abs(a-b)/(1+abs(a)+abs(b));max_err=max(max_err,err)
                assert err<1e-7, ('postinsert mismatch',v,y,a,b,seq,br)
    br=bounds(seq,n)
    opt=-val(query(seq,br,n,0.),0.)
    # reconstruct witness
    xx=[0.]*n;y=0.
    for v in range(n,0,-1):
        ss=snapshots[v];br=[snap[v][i][0] for i in ss]+[INF]
        poly=query(ss,br,v,y)
        x=der(poly,y);xx[v-1]=x
        if v>1:y=w[v-1]*x
    cost=sum(.5*diag[i]*xx[i]**2+c[i]*xx[i]+(lam[i] if lam[i]<0 or abs(xx[i])>1e-8 else 0.) for i in range(n))-sum(w[i]*xx[i-1]*xx[i] for i in range(1,n))
    assert abs(opt-cost)<1e-6*(1+abs(opt)+abs(cost)),('bad witness',opt,cost,xx)
    return opt,event_count,iid,max_err

def run():
    rng=random.Random(5319);count=0;events=0;err=0;start=time.time()
    for rep in range(350):
        n=rng.randrange(2,10)
        w=[0.]+[rng.uniform(.05,3) for i in range(n-1)]
        # diagonally dominant positive definite path
        diag=[rng.uniform(.05,2)+w[i]+(w[i+1] if i+1<n else 0.) for i in range(n)]
        c=[rng.uniform(-5,5) for _ in range(n)]
        lam=[rng.uniform(.02,3) if rng.random()<.9 else -rng.uniform(.1,1) for _ in range(n)]
        a,e,r,er=kinetic(diag,w,c,lam,True); b=brute(diag,w,c,lam)
        assert abs(a-b)<1e-6*(1+abs(a)+abs(b)),('brute mismatch',rep,n,a,b,diag,w,c,lam)
        count+=1;events+=e;err=max(err,er)
    print('PASS',count,'brute and full-envelope cases; kinetic deletions',events,'max relative envelope error',err,'seconds',time.time()-start)
if __name__=='__main__': run()

def run_nondominant():
    r=random.Random(90231); ne=0; cnt=0
    for rep in range(120):
        n=r.randrange(2,10)
        piv=[r.uniform(.3,2) for _ in range(n)]
        off=[0.]+[r.uniform(.15,1.6) for _ in range(1,n)]
        # SPD by LDL^T construction, may not be diagonally dominant.
        diag=[piv[i]+(off[i]**2*piv[i-1] if i else 0.) for i in range(n)]
        w=[0.]+[off[i]*piv[i-1] for i in range(1,n)]
        c=[r.uniform(-3,3) for _ in range(n)]
        lam=[r.uniform(.05,6) for _ in range(n)]
        a,e,_,_=kinetic(diag,w,c,lam,True);b=brute(diag,w,c,lam)
        assert abs(a-b)<1e-6*(1+abs(a)+abs(b)),(rep,a,b)
        cnt+=1;ne+=e
    print('PASS additional non-diagonally-dominant SPD cases',cnt,'kinetic deletions',ne)
if __name__=='__main__': run_nondominant()
