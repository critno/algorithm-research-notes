import math, random, bisect, time
from copy import deepcopy
INF=float('inf')

def val(p,x):return (.5*p[0]*x+p[1])*x+p[2]
def der(p,x):return p[0]*x+p[1]
def comp(k1,k2):
    if k1 is None:return k2
    a,b,e,g,l,d=k1; aa,bb,ee,gg,ll,dd=k2
    den=aa-g
    assert den>0,(den,k1,k2)
    v=l+ee
    return (a-b*b/den,b*bb/den,e+b*v/den,gg+bb*bb/den,ll+bb*v/den,d+dd+v*v/(2*den))
def trans(p,K):
    if K is None:return p
    a,b,e,g,l,d=K;h,k,c=p
    den=a-h;assert den>0,(den,p,K)
    v=e+k
    return (g+b*b/den,l+b*v/den,d+c+v*v/(2*den))
def restrict(p,I,K,y):
    a,b,e,g,l,d=K;h,k,c=p;D=a-h
    x=min(max((b*y+e+k)/D,I[0]),I[1])
    return .5*g*y*y+l*y+d+c+(b*y+e+k)*x-.5*D*x*x
def pair(p,I,K,q,J,L):
    # Numeric crossover for the small reference test; not production exact root routine.
    def d(y):return restrict(q,J,L,y)-restrict(p,I,K,y)
    lo=-1.;hi=1.
    for _ in range(100):
        if d(lo)<0:break
        lo*=2
    else:raise AssertionError(('cross low',p,I,K,q,J,L))
    for _ in range(100):
        if d(hi)>0:break
        hi*=2
    else:raise AssertionError(('cross high',p,I,K,q,J,L))
    for _ in range(64):
        mid=(lo+hi)/2
        if d(mid)<0:lo=mid
        else:hi=mid
    return (lo+hi)/2
def root_poly(p,q):
    a=.5*(q[0]-p[0]); b=q[1]-p[1]; c=q[2]-p[2]
    if abs(a)<1e-15*(1+abs(b)+abs(c)):
        assert b>0,('bad linear pair',p,q)
        return -c/b
    D=b*b-4*a*c
    assert D>0,('bad discriminant',p,q,D)
    s=math.sqrt(D)
    if b>0 and abs(-b+s)<.1*(abs(b)+s):
        return -2*c/(b+s)
    return (-b+s)/(2*a)
def bounds(seq,Q):
    br=[-INF]+[root_poly(Q[i],Q[j]) for i,j in zip(seq,seq[1:])]+[INF]
    assert all(br[j]<br[j+1]+1e-8*(1+abs(br[j])+abs(br[j+1])) for j in range(1,len(br)-2)),('bad bounds',seq,br)
    return br
def ask(P,y):
    seq,Q,br,_=P
    i=max(0,min(len(seq)-1,bisect.bisect_right(br,y)-1))
    return Q[seq[i]]
def triples(seq):return set(zip(seq,seq[1:],seq[2:]))
def check_mid_delete(p,I,K,q,J,L,r,R,M):
    x=pair(p,I,K,q,J,L);y=pair(q,J,L,r,R,M)
    return x>=y-1e-10*(1+abs(x)+abs(y))

def tree_kinetic(par,w,d,c,lam,check_all=True):
    n=len(par);ch=[[] for _ in par];sz=[1]*n
    for v in range(1,n):ch[par[v]].append(v)
    for v in range(n-1,0,-1):sz[par[v]]+=sz[v]
    profiles=[None]*n;uid=0; old_events=0; cross_events=0;splits=0;probes=0;maxerr=0.
    def new():
        nonlocal uid
        x=uid;uid+=1;return x
    def create_cert(T,Q,I):
        return tuple((Q[i],I[i]) for i in T),None
    for u in range(n-1,-1,-1):
        h=max(ch[u],key=lambda v:sz[v]) if ch[u] else -1
        lights=[v for v in ch[u] if v!=h]
        oldzero=sum(val(ask(profiles[v],0.),0.) for v in ch[u])
        wh=w[h] if h>=0 else 1.
        if h<0:
            f=new();seq=[f];Q={f:(0.,0.,0.)};br=[-INF,INF];cert={}
        else:
            r=profiles[h];seq=r[0][:];Q=r[1].copy();br=r[2][:];cert=r[3].copy()
        # Light profile sum: all finite breakpoints in variable t=wh*x.
        cuts=[]
        for l in lights:
            cuts += [z*wh/w[l] for z in profiles[l][2][1:-1]]
        cuts.sort()
        cc=[]
        for z in cuts:
            if not cc or abs(z-cc[-1])>1e-11*(1+abs(z)+abs(cc[-1])):cc.append(z)
        cuts=cc;regbr=[-INF]+cuts+[INF];K=[]
        for lo,hi in zip(regbr,regbr[1:]):
            mid=(lo+hi)/2 if math.isfinite(lo) and math.isfinite(hi) else (hi-1 if math.isfinite(hi) else (lo+1 if math.isfinite(lo) else 0.))
            la=lb=lc=0.
            for l in lights:
                p=ask(profiles[l],mid*w[l]/wh)
                # L(x) = sum F_l(w_l*x)
                la+=p[0]*w[l]**2;lb+=p[1]*w[l];lc+=p[2]
            K.append(((d[u]-la)/wh**2,1/wh,(lb-c[u])/wh,0.,0.,lc-lam[u]))
        # Split heavy records at region cuts. Preserve IDs not split.
        I={};reg={};ns=[];oldQ=Q.copy();Q={}
        for j,i in enumerate(seq):
            lo,hi=br[j],br[j+1]
            ins=[z for z in cuts if lo+1e-12*(1+abs(z))<z<hi-1e-12*(1+abs(z))]
            pts=[lo]+ins+[hi]
            if ins:splits+=len(ins)
            for a,b in zip(pts,pts[1:]):
                k=new() if ins else i;Q[k]=oldQ[i];I[k]=(a,b)
                mid=(a+b)/2 if math.isfinite(a) and math.isfinite(b) else (b-1 if math.isfinite(b) else (a+1 if math.isfinite(a) else 0.))
                r=bisect.bisect_right(cuts,mid);reg[k]=r;ns.append(k)
        seq=ns;src=seq[:]
        for T in list(cert):
            if T not in triples(seq) or len(set(reg[i] for i in T))!=1:del cert[T]
        for T in triples(seq):
            if len(set(reg[i] for i in T))==1 and T not in cert:cert[T]=create_cert(T,Q,I)
        # Cleanup using OLD certificate transforms for same region, DIRECT for cross-region,
        # source domains I never change during cleanup.
        while True:
            bad=None
            for T in zip(seq,seq[1:],seq[2:]):
                i,j,k=T
                if reg[i]==reg[j]==reg[k]:
                    snap,Kprev=cert[T];now=comp(Kprev,K[reg[i]])
                    fail=check_mid_delete(snap[0][0],snap[0][1],now,snap[1][0],snap[1][1],now,snap[2][0],snap[2][1],now)
                    if fail:bad=T;old_events+=1;break
                else:
                    fail=check_mid_delete(Q[i],I[i],K[reg[i]],Q[j],I[j],K[reg[j]],Q[k],I[k],K[reg[k]])
                    if fail:bad=T;cross_events+=1;break
            if bad is None:break
            seq.remove(bad[1]);newT=triples(seq)
            for T in list(cert):
                if T not in newT:del cert[T]
            for T in newT:
                if len(set(reg[i] for i in T))==1 and T not in cert:cert[T]=create_cert(T,Q,I)
        # Survivors full polynomial transform, before constant insertion.
        Qpre=Q.copy()
        Q={i:trans(Q[i],K[reg[i]]) for i in seq}
        br=bounds(seq,Q)
        if check_all:
            ys=[-100.,-10.,-1.,0.,1.,10.,100.]
            for a,b in zip(br,br[1:]):
                if math.isfinite(a) and math.isfinite(b):ys +=[a,b,(a+b)/2]
            for y in ys:
                full=max(restrict(Qpre[i],I[i],K[reg[i]],y) for i in src)
                got=val(Q[seq[min(len(seq)-1,bisect.bisect_right(br,y)-1)]],y)
                er=abs(full-got)/(1+abs(full)+abs(got));maxerr=max(maxerr,er);probes+=1
                assert er<1e-7,('preconstant mismatch',u,y,full,got,seq,br)
        # Update old same-region cert history, rebuild cross-region certs at new stable snapshot.
        I={i:(br[j],br[j+1]) for j,i in enumerate(seq)}
        for T in triples(seq):
            if T in cert:
                snap,Kprev=cert[T];cert[T]=(snap,comp(Kprev,K[reg[T[0]]]))
            else:cert[T]=create_cert(T,Q,I)
        # Constant insertion (scan for test).
        L=INF;R=-INF
        if lam[u]>=0:
            for j,i in enumerate(seq):
                a,b,e=Q[i];D=b*b-2*a*(e-oldzero)
                assert a>0
                if D<=1e-12*(1+abs(b*b)+abs(2*a*(e-oldzero))):continue
                x=(-b-math.sqrt(D))/a;y=(-b+math.sqrt(D))/a
                lo=max(x,br[j]);hi=min(y,br[j+1])
                if lo<hi-1e-10*(1+abs(lo)+abs(hi)):
                    L=min(L,lo);R=max(R,hi)
        if L<R:
            ns=[];QQ={};inserted=False
            for j,i in enumerate(seq):
                lo,hi=br[j],br[j+1]
                if hi<=L or lo>=R:
                    if lo>=R and not inserted:
                        k=new();ns.append(k);QQ[k]=(0.,0.,oldzero);inserted=True
                    ns.append(i);QQ[i]=Q[i]
                    continue
                if lo<L:k=new();ns.append(k);QQ[k]=Q[i]
                if not inserted:k=new();ns.append(k);QQ[k]=(0.,0.,oldzero);inserted=True
                if hi>R:k=new();ns.append(k);QQ[k]=Q[i]
            seq,Q=ns,QQ
            br=bounds(seq,Q);I={i:(br[j],br[j+1]) for j,i in enumerate(seq)}
            Tset=triples(seq)
            for T in list(cert):
                if T not in Tset:del cert[T]
            for T in Tset:
                if T not in cert:cert[T]=create_cert(T,Q,I)
        profiles[u]=(seq,Q,br,cert)
    opt=-val(ask(profiles[0],0.),0.)
    x=[0.]*n
    for u in range(n):
        x[u]=der(ask(profiles[u],w[u]*x[par[u]] if u else 0.),w[u]*x[par[u]] if u else 0.)
    cost=sum(.5*d[i]*x[i]**2+c[i]*x[i]+(lam[i] if lam[i]<0 or abs(x[i])>1e-8 else 0.) for i in range(n))-sum(w[i]*x[i]*x[par[i]] for i in range(1,n))
    assert abs(cost-opt)<1e-6*(1+abs(cost)+abs(opt)),('witness error',cost,opt,x)
    return opt,old_events,cross_events,splits,maxerr,probes

def brute(par,w,d,c,lam):
    n=len(par);best=INF
    for mask in range(1<<n):
        dd=d[:];cc=c[:];v=sum(lam[i] for i in range(n) if mask>>i&1)
        for i in range(n-1,-1,-1):
            if not(mask>>i&1):continue
            v-=.5*cc[i]**2/dd[i]
            if i and mask>>par[i]&1:
                p=par[i];dd[p]-=w[i]**2/dd[i];cc[p]+=w[i]*cc[i]/dd[i]
        best=min(best,v)
    return best

def run():
    r=random.Random(5621);cnt=oe=ce=sp=pr=0;maxerr=0.;start=time.time()
    for rep in range(350):
        n=r.randrange(2,11)
        par=[-1]+[r.randrange(i) for i in range(1,n)]
        # SPD by tree LDL^T with leaf elimination; half diagonally dominant, half not.
        if rep%2:
            w=[0.]+[r.uniform(.1,2.4) for i in range(1,n)]
            d=[r.uniform(.1,2) for _ in par]
            for i in range(1,n):d[i]+=w[i];d[par[i]]+=w[i]
        else:
            piv=[r.uniform(.4,2.5) for _ in par]
            w=[0.]+[r.uniform(.05,1.2)*piv[i] for i in range(1,n)]
            d=piv[:]
            for i in range(1,n):d[par[i]]+=w[i]**2/piv[i]
        c=[r.uniform(-4,4) for _ in par]
        lam=[r.uniform(.03,5) if r.random()<.94 else -r.uniform(.1,1) for _ in par]
        a,e,ce0,sp0,er,probes=tree_kinetic(par,w,d,c,lam,True)
        b=brute(par,w,d,c,lam)
        assert abs(a-b)<1e-6*(1+abs(a)+abs(b)),('brute fail',rep,a,b,par,w,d,c,lam)
        cnt+=1;oe+=e;ce+=ce0;sp+=sp0;pr+=probes;maxerr=max(maxerr,er)
    print('PASS',cnt,'random SPD tree exhaustive support cases; old-certificate deletions',oe,'cross-region deletions',ce,'splits',sp,'profile probes',pr,'max relative error',maxerr,'seconds',time.time()-start)

if __name__=='__main__':run()
