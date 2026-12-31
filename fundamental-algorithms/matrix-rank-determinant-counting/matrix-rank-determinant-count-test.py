#!/usr/bin/env python3
"""Exact finite checks of dense map transforms, rank-moment interpolation,
and canonical valuation-pivot PLUQ. No external counting engine is run."""
from collections import Counter
from fractions import Fraction
from itertools import permutations, product
from math import factorial, prod, isqrt
from random import Random

rng=Random(6313500); ST=Counter()
def mm(A,B,m):
    return [[sum(x*y for x,y in zip(row,col))%m for col in zip(*B)] for row in A]
def det(A,m=None):
    k=len(A);v=0
    for q in permutations(range(k)):
        inv=sum(q[i]>q[j] for i in range(k) for j in range(i+1,k))
        v+=(-1)**inv*prod(A[i][q[i]] for i in range(k))
    return v if m is None else v%m
def nu(x,p,a):
    x%=p**a
    if x==0:return a
    j=0
    while x%p==0:x//=p;j+=1
    return j
def parity(pi):
    return sum(pi[i]>pi[j] for i in range(len(pi)) for j in range(i+1,len(pi)))&1

def canonical(A,p,a):
    k=len(A);m=p**a
    U=[[x%m for x in row] for row in A]
    L=[[int(i==j) for j in range(k)] for i in range(k)]
    pi=list(range(k));sigma=list(range(k));ee=[]
    for j in range(k):
        e,_,_,t,c=min((nu(U[t][c],p,a),pi[t],sigma[c],t,c) for t in range(j,k) for c in range(j,k))
        U[j],U[t]=U[t],U[j];pi[j],pi[t]=pi[t],pi[j]
        for s in range(j): L[j][s],L[t][s]=L[t][s],L[j][s]
        for row in U:row[j],row[c]=row[c],row[j]
        sigma[j],sigma[c]=sigma[c],sigma[j]
        ee.append(e)
        P=p**e;Q=p**(a-e)
        assert U[j][j]%P==0
        if e<a:
            assert (U[j][j]//P)%p!=0
            inv=pow(U[j][j]//P,-1,Q)
        else:
            assert U[j][j]==0 and Q==1
            inv=0
        for t in range(j+1,k):
            assert U[t][j]%P==0
            h=U[t][j]//P*inv%Q
            L[t][j]=h
            assert 0<=h<Q and (h*U[j][j]-U[t][j])%m==0
            for c in range(j,k):U[t][c]=(U[t][c]-h*U[j][c])%m
            assert U[t][j]==0
            ST["unique_nonunit_pivot_quotients"]+=e>0
        ST["canonical_pivot_stages"]+=1
    return pi,sigma,L,U,ee

def valid_static(A,p,a,pi,sigma,L,U,ee):
    k=len(A);m=p**a
    if sorted(pi)!=list(range(k)) or sorted(sigma)!=list(range(k)):return False
    if len(ee)!=k or any(not (0<=e<=a) for e in ee) or ee!=sorted(ee):return False
    if any(not 0<=L[i][j]<m or not 0<=U[i][j]<m for i in range(k) for j in range(k)):return False
    for j in range(k):
        if L[j][j]!=1:return False
        for t in range(j+1,k):
            if U[t][j]!=0 or L[j][t]!=0:return False
            if not 0<=L[t][j]<p**(a-ee[j]):return False
        if nu(U[j][j],p,a)!=ee[j]:return False
        if j>0 and ee[j-1]==ee[j]==a and sigma[j-1]>sigma[j]:return False
        for c in range(j,k):
            if U[j][c]%(p**ee[j]):return False
            if c>j and sigma[c]<sigma[j] and (U[j][c]//p**ee[j])%p:return False
    M=[]
    for s in range(k):M.append(pi[s] if not s or ee[s]!=ee[s-1] else max(pi[s],M[-1]))
    for s in range(k):
        for t in range(s,k):
            if L[t][s]%p and pi[t]<M[s]:return False
    PAQ=[[A[i][j]%m for j in sigma] for i in pi]
    if mm(L,U,m)!=PAQ:return False
    return True

def verify(A,p,a,explicit=False):
    k=len(A);m=p**a;truth=det(A,m)
    C=canonical(A,p,a)
    if C is None:
        raise AssertionError("zero-tail continuation must always exist")
    else:
        pi,sigma,L,U,ee=C
        PAQ=[[A[i][j]%m for j in sigma] for i in pi]
        assert mm(L,U,m)==PAQ
        ans=(-1)**(parity(pi)^parity(sigma))*prod(U[i][i] for i in range(k))%m
        assert ans==truth
        assert (sum(ee)<a)==(truth!=0)
        assert valid_static(A,p,a,*C)
        ST["valid_all_static_factorizations"]+=1
        if truth:
            ST["valid_nonzero_static_factorizations"]+=1
            ST["nonunit_determinants"]+=truth%p==0
        # Explicit residual-level witness and independence criterion.
        for j in range(k):
            for t in range(j,k):
                RR=[sum(L[t][s]*U[s][c] for s in range(j,k))%m for c in range(j,k)]
                assert all(v%p**ee[j]==0 for v in RR)
                if ee[j]==a:
                    assert not any(RR) and pi[t]>=pi[j] and sigma[t]>=sigma[j]
                    ST["zero_tail_residual_rows"]+=1
                    continue
                eligible=any(nu(v,p,a)==ee[j] for v in RR)
                via_L=any(ee[s]==ee[j] and L[t][s]%p for s in range(j,t+1))
                assert eligible==via_L
                assert not eligible or pi[t]>=pi[j]
                ST["residual_row_eligibility_equivalences"]+=1
    ST["canonical_matrices_checked"]+=1
    ST["zero_determinants"]+=truth==0
    if explicit:
        # Exhaustively enumerate P,Q,L. U is uniquely determined by L^{-1}PAQ,
        # even in a composite modulus because L is unit lower triangular.
        count=0
        pos=[(t,s) for t in range(k) for s in range(t)]
        for pi in permutations(range(k)):
            for sigma in permutations(range(k)):
                X=[[A[i][j]%m for j in sigma] for i in pi]
                for lam in product(range(m),repeat=len(pos)):
                    L=[[int(i==j) for j in range(k)] for i in range(k)]
                    for (t,s),v in zip(pos,lam):L[t][s]=v
                    U=[]
                    for t in range(k):
                        U.append([(X[t][c]-sum(L[t][s]*U[s][c] for s in range(t)))%m for c in range(k)])
                    ee=[nu(U[j][j],p,a) for j in range(k)]
                    ok=valid_static(A,p,a,pi,sigma,L,U,ee)
                    count+=ok
                    ST["all_static_candidate_factorizations"]+=1
        assert count==1
        ST["brute_uniqueness_matrices"]+=1

for p,a in [(2,1),(2,2),(2,3),(3,1),(3,2),(5,1)]:
    m=p**a
    for x in product(range(m),repeat=4):
        A=[list(x[:2]),list(x[2:])]
        # Exhaust all witnesses on the small p=2^2 domain and sample others.
        verify(A,p,a,explicit=(m<=4 or rng.random()<0.006))
for i in range(450):
    p=rng.choice([2,3,5,7]);a=rng.randint(1,5);k=rng.randint(1,4);m=p**a
    A=[[rng.randrange(m) for _ in range(k)] for _ in range(k)]
    verify(A,p,a)
for i in range(12):
    p=2;a=2;k=3;m=4
    A=[[rng.randrange(m) for _ in range(k)]for _ in range(k)]
    verify(A,p,a,explicit=True)

def rank(A,p):
    if not A:return 0
    B=[[v%p for v in row] for row in A]
    row=0
    for j in range(len(B[0])):
        t=next((t for t in range(row,len(B)) if B[t][j]%p),None)
        if t is None:continue
        B[row],B[t]=B[t],B[row]
        h=pow(B[row][j],-1,p)
        B[row]=[v*h%p for v in B[row]]
        for t in range(row+1,len(B)):
            h=B[t][j];B[t]=[(u-h*v)%p for u,v in zip(B[t],B[row])]
        row+=1
        if row==len(B):break
    return row
def lagrange_moment(M,z,i):
    a=[1];b=1
    for j,v in enumerate(z):
        if j==i:continue
        a2=[0]*(len(a)+1)
        for l,c in enumerate(a):a2[l]-=c*v;a2[l+1]+=c
        a=a2;b*=z[i]-v
    q,r=divmod(sum(x*y for x,y in zip(a,M)),b)
    assert r==0
    return q
for it in range(55):
    R=rng.randint(1,3);S=rng.randint(1,3);p=rng.choice([2,3,5]);k=min(R,S)
    boxes=[]
    for i in range(R*S):
        l=rng.randrange(p);u=rng.randrange(l,p);boxes.append(range(l,u+1))
    C=Counter();M=[0]*(k+1)
    for x in product(*boxes):
        A=[list(x[i*S:(i+1)*S]) for i in range(R)]
        rankA=rank(A,p);C[rankA]+=1
        for l in range(k+1):
            M[l]+=p**(l*(S-rankA))
            ST["rank_kernel_moment_terms"]+=1
        if rng.random()<0.12:
            cnt=sum(all(not v[0] for v in mm(A,[[c] for c in y],p)) for y in product(range(p),repeat=S))
            assert cnt==p**(S-rankA)
            ST["explicit_kernel_counts"]+=1
    z=[p**(S-r) for r in range(k+1)]
    assert [lagrange_moment(M,z,r) for r in range(k+1)]==[C[r] for r in range(k+1)]
    ST["rank_distribution_boxes"]+=1
for i in range(40):
    k=2;N=rng.choice([1,2,3]);B=factorial(k)*N**k
    a=(2*B).bit_length();m=2**a
    D=Counter();R=Counter()
    for v in product(range(-N,N+1),repeat=4):
        A=[v[:2],v[2:]]
        q=det(A);r=det(A,m)
        assert r==q%m and (r if r<=B else r-m)==q
        D[q]+=1;R[r]+=1
    l=rng.randint(-B,B);u=rng.randint(l,B)
    expect=sum(v for q,v in D.items() if l<=q<=u)
    got=sum(v for r,v in R.items() if l<=(r if r<=B else r-m)<=u)
    assert expect==got
    ST["signed_integer_interval_tests"]+=1

# Exact shared-input transforms for dense fixed-degree maps of degree 2 or 3.
def dft(x,omega,F,inv=False):
    L=len(x)
    if inv:omega=pow(omega,-1,F);s=pow(L,-1,F)
    else:s=1
    return [s*sum(v*pow(omega,i*j,F) for j,v in enumerate(x))%F for i in range(L)]
def fft2(A,w,F,inv=False):
    rows=[dft(row,w,F,inv) for row in A]
    cols=[dft(list(col),w,F,inv) for col in zip(*rows)]
    return [list(col) for col in zip(*cols)]
def grid(x,d,L,R):
    a=[[0]*L for _ in range(L)]
    for j in range(d):
        for i in range(d):x,v=divmod(x,R);a[j][i]=v
    assert x==0
    return a
def conv(A,B,L):
    C=[[0]*L for _ in range(L)]
    ptsA=[(i,j,A[j][i]) for j in range(L) for i in range(L) if A[j][i]]
    ptsB=[(i,j,B[j][i]) for j in range(L) for i in range(L) if B[j][i]]
    for x,y,a in ptsA:
        for u,v,b in ptsB:
            assert y+v<L and x+u<L
            C[y+v][x+u]+=a*b
    return C
for it in range(48):
    D=rng.choice([2,3]);d=rng.choice([1,2]);r=rng.randint(2,6);s=rng.randint(1,5)
    L=1
    while L<(D+1)*d:L*=2
    m=rng.randint(2,200);R=1<<((m.bit_length()+2+d*d-1)//(d*d)+1)
    xs=[rng.randrange(m) for _ in range(r)]
    maps=[]
    for o in range(s):
        terms=[]
        for j in range(rng.randint(2,9)):
            coeff=rng.randint(-2*m,2*m)%m
            seq=tuple(rng.randrange(r) for _ in range(rng.randint(0,D)))
            terms.append((coeff,seq))
        maps.append(terms)
    bound=max(map(len,maps))*(d*d*R)**(D+1)
    J=((bound.bit_length()+L//2-1)//(L//2))*(L//2)
    F=(1<<J)+1;w=pow(2,2*J//L,F)
    assert pow(w,L//2,F)==F-1
    G=[grid(x,d,L,R)for x in xs]
    X=[fft2(g,w,F)for g in G]
    Cmaps=[[(grid(c,d,L,R),seq) for c,seq in terms] for terms in maps]
    FFTs=[[(fft2(g,w,F),seq) for g,seq in terms] for terms in Cmaps]
    Y=[[[0]*L for _ in range(L)] for _ in range(s)]
    for j in range(L):
        for i in range(L):
            for o,terms in enumerate(FFTs):
                Y[o][j][i]=sum(g[j][i]*prod(X[t][j][i]for t in seq)for g,seq in terms)%F
                ST["dense_polynomial_frequency_outputs"]+=1
            ST["dense_polynomial_vector_cells"]+=1
    for o,terms in enumerate(Cmaps):
        truth=[[0]*L for _ in range(L)]
        for g,seq in terms:
            P=g
            for t in seq:P=conv(P,G[t],L)
            for j in range(L):
                for i in range(L):truth[j][i]+=P[j][i]
        Z=fft2(Y[o],w,F,inv=True)
        assert Z==truth and all(0<=z<F for row in Z for z in row)
        val=sum(Z[j][i]*R**(i+d*j)for i in range(L)for j in range(L))
        want=sum(c*prod(xs[t]for t in seq)for c,seq in maps[o])
        assert val==want and divmod(val,m)==divmod(want,m)
        ST["dense_polynomial_outputs"]+=1
        ST["dense_polynomial_coefficients"]+=L*L
    ST["shared_dense_polynomial_cases"]+=1
for i in range(400):
    p=rng.choice([2,3,5,7,19]);a=rng.randint(1,55);e=rng.randrange(a)
    m=p**a;h=max(1,isqrt(m.bit_length()));radix=1<<h
    for w in [p**e,p**(a-e)]:
        limbs=[(w>>(h*j))%(radix)for j in range((m.bit_length()+h-1)//h)]
        assert sum(v*radix**j for j,v in enumerate(limbs))==w
        ST["short_address_power_limb_checks"]+=len(limbs)

# Mixed-size CRT reducer and exact small-block local determinant reader.
def det_reader(A,m):
    k=len(A);B=[[int(i==j) for j in range(k)] for i in range(k)]
    traces=[0]
    for j in range(1,k+1):
        B=[[sum(x*y for x,y in zip(row,col)) for col in zip(*A)] for row in B]
        traces.append(sum(B[i][i] for i in range(k)))
    E=[1]
    for j in range(1,k+1):
        v=sum((-1)**(i-1)*E[j-i]*traces[i] for i in range(1,j+1))
        q,r=divmod(v,j)
        assert r==0
        E.append(q)
        ST["integer_trace_newton_divisions"]+=1
    assert E[-1]%m==det(A,m)
    ST["small_block_determinant_readers"]+=1
    return E[-1]%m
def groups_of_components(factors,L):
    # tuple (modulus,prime,exponent) large; composite small blocks tagged p=0.
    small=[];large=[]
    for p,a in factors:
        M=p**a
        if M.bit_length()>L:large.append((M,p,a))
        else:small.append(M)
    blocks=[];prev=1
    for m in small:
        prev*=m
        if prev.bit_length()>=L:
            assert prev.bit_length()<=2*L
            blocks.append((prev,0,0));prev=1
    if prev>1:blocks.append((prev,0,0))
    gd={}
    for item in large:
        b=item[0].bit_length()
        beta=1<<(b-1).bit_length()
        gd.setdefault(beta,[]).append(item)
    ans=list(gd.items())
    if blocks:ans.append((2*L,blocks))
    return ans
def tree_remainders(x,gg):
    if len(gg)==1:return [x%gg[0]]
    mid=len(gg)//2;g1,g2=gg[:mid],gg[mid:]
    m1,m2=prod(g1),prod(g2)
    q1,r1=divmod(x,m1);q2,r2=divmod(x,m2)
    assert x==q1*m1+r1==q2*m2+r2
    ST["remainder_tree_child_edges"]+=2
    return tree_remainders(r1,g1)+tree_remainders(r2,g2)
def reduce_all(x,groups):
    group_mods=[prod(v[0] for v in items) for beta,items in groups]
    group_rem=tree_remainders(x,group_mods)
    out={}
    for (beta,items),g in zip(groups,group_rem):
        h=max(1,(prod(v[0]for v in items).bit_length()+beta-1)//beta)
        chunks=[(g>>(beta*j))%(1<<beta) for j in range(h)]
        assert sum(t<<(beta*j) for j,t in enumerate(chunks))==g
        assert len(chunks)*beta+len(items)*beta <= 6*(prod(v[0]for v in items).bit_length()+beta)
        for m,p,a in items:
            c=[pow(2,beta*j,m) for j in range(h)]
            y=sum(t*u for t,u in zip(c,chunks))%m
            assert y==x%m
            out[m]=y
            ST["group_affine_remainder_checks"]+=1
    return out
def crt(rem,mods):
    M=prod(mods)
    return sum(r*(M//m)*pow(M//m,-1,m) for r,m in zip(rem,mods))%M
for i in range(100):
    ps=rng.sample([2,3,5,7,11,13,17,19,23,29],rng.randint(2,8))
    pp=[(p,rng.randint(1,65) if i%4==0 else rng.randint(1,10)) for p in ps]
    M=prod(p**a for p,a in pp)
    b=M.bit_length()+8
    L=2
    while L**4<b**3:L+=1
    # Also force some small widths for robust branch coverage.
    if i%3==0:L=max(3,L//3)
    groups=groups_of_components(pp,L)
    mods=[m for _,items in groups for m,p,a in items]
    assert prod(mods)==M
    k=rng.randint(1,4)
    A=[[rng.randrange(M) for _ in range(k)] for _ in range(k)]
    AA=[[reduce_all(x,groups) for x in row]for row in A]
    z=det(A,M)
    z_i=reduce_all(z,groups)
    out={}
    for _,items in groups:
        for m,p,a in items:
            B=[[vals[m] for vals in row] for row in AA]
            if p:
                C=canonical(B,p,a);assert valid_static(B,p,a,*C)
                pi,sigma,Lm,U,ee=C
                ans=(-1)**(parity(pi)^parity(sigma))*prod(U[t][t]for t in range(k))%m
                ST["large_prime_power_component_checks"]+=1
            else:
                ans=det_reader(B,m)
            assert ans==z_i[m]
            out[m]=ans
    assert crt([out[m]for m in mods],mods)==z
    ST["mixed_scale_composite_determinant_cases"]+=1
print("PASS: exact zero-inclusive canonical valuation factorization, rank moments, shared polynomial transforms, composite reduction")
for k,v in sorted(ST.items()):print(f"{k}: {v:,}")
