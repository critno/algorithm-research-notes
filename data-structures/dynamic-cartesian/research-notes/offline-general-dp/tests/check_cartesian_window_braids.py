"""Small independent semantic audit. Deliberately expands words. No complexity claim."""
import random, sys
from itertools import pairwise
R=random.Random(521718)
def pick(S,key):
    return max(S,key=key.get,default=None)
def state(S,key):
    if not S: return ()
    c=pick(S,key)
    i=S.index(c)
    return (c,state(S[:i],key),state(S[i+1:],key))
def groups(n,holes):
    G=[]; block=[]
    for p in range(n):
        if p in holes:
            if block: G.append(block)
            block=[]
        else: block.append(p)
    if block:G.append(block)
    return G
def records(seq,key):
    h=-1
    for p in seq:
        if key[p]>h:
            h=key[p];yield p
def gap(T,p,k,K):
    return (max((x for x in T if x<p and K[x]>k),default=-1),
            min((x for x in T if x>p and K[x]>k),default=len(K)))
def slots(T,K):
    out={(-1,len(K)):[]}
    for c in T:
        a,b=gap(T,c,K[c],K)
        out[(a,c)]=[];out[(c,b)]=[]
    return out
def build(G,C,K):
    T=[pick(g,K) for g in G]; d=slots(T,K)
    for g,c in zip(G,T):
        for color,S in [('B',g),('R',g[::-1])]:
            for p in records(S,K):
                if p==c:break
                # actual fixed side of p within original atom
                i=g.index(p)
                if color=='R':
                    j=max(u for u in range(i) if K[g[u]]>K[p])
                    side=g[j+1:i]
                else:
                    j=min(u for u in range(i+1,len(g)) if K[g[u]]>K[p])
                    side=g[i+1:j]
                d[gap(T,p,K[p],K)].append((K[p],color,p,state(side,K)))
    for p,h in C:
        d[gap(T,p,h,K)].append((h,'M',p,()))
    return T,{ab:sorted(w,reverse=True) for ab,w in d.items()}
def route(T,F,d,L,K):
    out=slots(F,K)
    events=[]
    for (a,b),w in d.items():
        low=[K[c] for c in T if a<c<b]
        stop=max(low,default=-1)
        part=[]
        for h,c,p,s in w+[(stop,'M',-1,())]:
            if c!='M':
                part.append((h,c,p,s));continue
            events.append((h,a,b,p,part));part=[]
    for h,a,b,p,part in sorted(events,reverse=True):
            # walls strictly higher than this lower cut
            walls=[a]+[u for u in F if a<u<b and K[u]>h]+[b]
            left=tuple(walls[:2]); right=tuple(walls[-2:])
            if left==right:out[left].extend(part)
            else:
                out[left].extend(i for i in part if i[1]=='R')
                out[right].extend(i for i in part if i[1]=='B')
            part=[]
            if (p,h) in L:
                out[gap(F,p,h,K)].append((h,'M',p,()))
    return out
def compact(F,d,coarse,K):
    T=[pick(g,K) for g in coarse]; keep=set(T)
    # For every fine champion, coarse group id
    grp={p:i for i,g in enumerate(coarse) for p in g}
    out=slots(T,K)
    def rec(a,b,S):
        c=pick(S,K)
        if c is None:
            live=(a==-1 or b==len(K) or grp[a]!=grp[b])
            node=None if live else ()
        else:
            i=S.index(c)
            ll,lw,lt=rec(a,c,S[:i]);rl,rw,rt=rec(c,b,S[i+1:])
            live=ll or rl
            if ll and rl:
                assert c in keep
                A,B=gap(T,c,K[c],K)
                out[A,c]=lw;out[c,B]=rw;node=c
            elif ll or rl:
                assert c not in keep
                w=[(K[c],'R' if rl else 'B',c,lt if rl else rt)]
                return True,d[a,b]+w+(rw if rl else lw),rt if rl else lt
            else:node=(c,lt,rt)
        if live:return True,d[a,b],node
        for k,col,x,side in reversed(d[a,b]):
            assert col!='M'
            node=(x,side,node) if col=='R' else (x,node,side)
        return False,[],node
    live,w,node=rec(-1,len(K),F)
    assert live
    out[-1,len(K)]=w
    return out
def evaluate(T,d,K):
    def rec(a,b,S):
        c=pick(S,K)
        if c is None:node=()
        else:
            i=S.index(c)
            node=(c,rec(a,c,S[:i]),rec(c,b,S[i+1:]))
        for h,col,p,side in reversed(d[a,b]):
            if col=='M':continue
            node=(p,side,node) if col=='R' else (p,node,side)
        return node
    return rec(-1,len(K),T)
def audit(n):
    h=R.random()
    H={x for x in range(n) if R.random()<h}
    X={x for x in H if R.randrange(2)}
    Z=H-X
    keys=iter(R.sample(range(1,n*8+1),n*6))
    K={p:next(keys) for p in range(n)}
    # Some true interval tests with reserved sentinel positions
    if n>=3 and R.randrange(4)==0:
        l,r=sorted(R.sample(range(n),2))
        H.update([l,r]);X.update(H);Z=set()
        K[l]=8*n+2;K[r]=8*n+1
    else:l=None
    C=[(p,K[p]) for p in H]+[(p,next(keys)) for p in H for i in range(R.randrange(4))]
    L={(p,k) for p,k in C if p in Z and (k==K[p] or R.randrange(2))}
    G=groups(n,H); F=sorted(G+[[x] for x in X]); W=groups(n,Z)
    P,d=build(G,C,K);A,f=build(F,L,K);B,g=build(W,L,K)
    ans=route(P,A,d,L,K)
    for ab,w in ans.items():
        assert w==sorted(w,reverse=True), (ab,w,P,A,d)
    assert ans==f
    assert compact(A,ans,W,K)==g
    s=evaluate(A,ans,K)
    assert s==state([x for G1 in W for x in G1],K)
    if l is not None:
        assert s[0]==l and s[2][0]==r and s[2][1]==state(list(range(l+1,r)),K)
    return l is not None
def audit_count(n):
    H={p for p in range(n) if R.randrange(3)==0}
    K2=iter(R.sample(range(1,n*10),n*4))
    K={i:next(K2) for i in range(n)}
    V={p:[K[p]]+[next(K2) for _ in range(R.randrange(3))] for p in H}
    sub={p for p in H if R.randrange(2)}
    Ed={p:R.choice(V[p]) for p in H}
    KW=K|Ed
    def seams(a,b):
        if b-a<2:return
        g=(a+b)//2
        yield a,g,b
        yield from seams(a,g)
        yield from seams(g,b)
    def word(L,Ri,holes,keys):
        rr=[(keys[p],0,p) for p in records([i for i in L if i not in holes],keys)]
        bb=[(keys[p],1,p) for p in records([i for i in Ri if i not in holes],keys)]
        m=min(max([r[0] for r in rr],default=-1),max([b[0] for b in bb],default=-1))
        return sorted(t for t in rr+bb if t[0]<=m)
    def ishard(L,Ri,holes,keys):
        if set(L)&holes and set(Ri)&holes:return True
        if not set(L)&holes and not set(Ri)&holes:return False
        if set(Ri)&holes:L,Ri=Ri,L
        left,right=min(set(L)&holes),max(set(L)&holes)
        champions={pick(G,keys) for G in groups(n,holes) if left<G[0] and G[-1]<right}
        z=-1;M=max(keys[x] for x in Ri)
        for x in L:
            vals=V[x] if x in holes else [keys[x]] if x in champions else []
            if any(z<k<=M for k in vals):return True
            if x not in holes:z=max(z,keys[x])
        return False
    for a,g,b in seams(0,n):
        A=list(reversed(range(a,g))); B=list(range(g,b))
        parent=ishard(A,B,H,K)
        if parent:continue
        assert not ishard(A,B,sub,KW)
        if set(B)&H:A,B=B,A
        u=word(A,B,H,K); w=word(A,B,sub,KW)
        if u==w: continue
        q=next(i for i,p in enumerate(A) if p in H)
        z=max([K[x] for x in A[:q]],default=-1)
        v=[t for t in u if t[0]<=z]+[(K[p],1,p) for p in records(B,K) if K[p]>z]
        assert v==w,(A,B,K,H,sub,u,v,w)

if __name__=='__main__':
    t=int(sys.argv[1]) if len(sys.argv)>1 else 10000
    print('sentinel checks',sum(audit(R.randrange(1,34)) for _ in range(t)), 'total', t)
    for i in range(t):audit_count(R.randrange(1,34))
    print('soft seam checks', t)
