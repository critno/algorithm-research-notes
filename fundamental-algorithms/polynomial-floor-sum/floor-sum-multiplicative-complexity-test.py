#!/usr/bin/env python3
"""Finite matrix-frequency, circuit normal-form, PS floor/residue checks.
Does not execute the imported counting engine or its analytic prime evaluator."""
from collections import Counter
from math import isqrt, comb
from random import Random

rng=Random(202612311459)
stats=Counter()

def feval(a,x):
    v=0
    for c in reversed(a):v=v*x+c
    return v

def dft(a,w,M,inv=False):
    n=len(a)
    if inv:
        w=pow(w,-1,M)
        r=pow(n,-1,M)
    else:r=1
    return [r*sum(a[j]*pow(w,i*j,M) for j in range(n))%M for i in range(n)]

def fft2(A,w,M,inv=False):
    n=len(A)
    rows=[dft(row,w,M,inv) for row in A]
    out=[dft(list(col),w,M,inv) for col in zip(*rows)]
    return [list(col) for col in zip(*out)]

def togrid(x,d,R):
    a=[[0]*(2*d) for _ in range(2*d)]
    for j in range(d):
        for i in range(d):
            x,v=divmod(x,R)
            a[j][i]=v
    assert x==0
    return a

def direct_conv(A,B):
    n=len(A)
    d=n//2
    C=[[0]*n for _ in range(n)]
    for j in range(d):
        for i in range(d):
            for v in range(d):
                for u in range(d):
                    C[j+v][i+u]+=A[j][i]*B[v][u]
    return C

def flatten(A,d):
    f=[0]*(2*d*d)
    n=len(A)
    cnt=[0]*len(f)
    for j in range(n):
        for i in range(n):
            if i>2*d-2 or j>2*d-2:
                assert A[j][i]==0
                continue
            k=i+j*d
            f[k]+=A[j][i]
            cnt[k]+=1
    assert max(cnt)<=2
    return f

def carry_check(a,b,c,R):
    """Signed coefficient equality a = b + c, exact integer carry chain."""
    u=0
    n=max(len(a),len(b),len(c))
    for i in range(n):
        z=u+(a[i] if i<len(a) else 0)-(b[i] if i<len(b) else 0)-(c[i] if i<len(c) else 0)
        u,r=divmod(z,R)
        assert r==0
        stats["unique_signed_carry_steps"]+=1
    assert u==0

def dense_map_test(A,x,m,d,h):
    R=1<<h;n=2*d
    # Choose padded shape big enough for all quotient words as in the theorem.
    r=len(x);s=len(A)
    ell=d*d
    assert r*m<R**ell
    bound=r*ell*(R-1)**2
    J=((bound.bit_length()+d-1)//d)*d
    while 1<<J<=bound:J+=d
    F=(1<<J)+1
    w=pow(2,J//d,F)
    assert pow(w,d,F)==F-1 and pow(w,n,F)==1
    for k in range(n):
        assert sum(pow(w,k*j,F) for j in range(n))%F==(n if k==0 else 0)%F
    # All coefficients are canonical mod m.
    A=[[v%m for v in row] for row in A]
    xx=[v%m for v in x]
    G=[togrid(v,d,R) for v in xx]
    X=[fft2(g,w,F) for g in G]
    AG=[[togrid(v,d,R) for v in row] for row in A]
    AF=[[fft2(g,w,F) for g in row] for row in AG]
    stats["input_transforms_shared"]+=r
    Y=[[[0]*n for _ in range(n)] for _ in range(s)]
    for j in range(n):
        for i in range(n):
            for k in range(s):
                Y[k][j][i]=sum(AF[k][l][j][i]*X[l][j][i] for l in range(r))%F
                stats["frequency_output_dot_checks"]+=1
            stats["frequency_vector_vertices"]+=1
    Z=[fft2(y,w,F,inv=True) for y in Y]
    for k in range(s):
        expected=[[0]*n for _ in range(n)]
        for l in range(r):
            C=direct_conv(AG[k][l],G[l])
            for j in range(n):
                for i in range(n):expected[j][i]+=C[j][i]
        assert Z[k]==expected
        assert all(0<=v<F and v<=bound for row in Z[k] for v in row)
        stats["integer_convolution_coefficients"]+=n*n
        f=flatten(Z[k],d)
        y=sum(v*R**i for i,v in enumerate(f))
        assert y==sum(c*v for c,v in zip(A[k],xx))
        q,z=divmod(y,m)
        assert 0<=q<r*m and 0<=z<m
        # Quotient product raw convolution plus z digit carry.
        qm=flatten(direct_conv(togrid(q,d,R),togrid(m,d,R)),d)
        zz=[(z//R**i)%R for i in range(ell)]
        carry_check(f,qm,zz,R)
        assert z==sum(c*v for c,v in zip(A[k],xx))%m
        stats["canonical_dot_outputs"]+=1

for d in [1,2,4]:
    for i in range(35):
        r=rng.randrange(1,8);s=rng.randrange(1,8)
        m=rng.randrange(2,400)
        # B enough for r*m; shape d0 fixed, choose h to fit.
        h=max(2,((r*m).bit_length()+d*d-1)//(d*d)+1)
        A=[[rng.randrange(-2*m,2*m+1) for _ in range(r)] for _ in range(s)]
        x=[rng.randrange(m) for _ in range(r)]
        dense_map_test(A,x,m,d,h)
        stats["dense_matrix_gadget_cases"]+=1

# Circuit consists of explicit known scalar/linear gates and general multiplications.
def eval_circuit(circuit,x,m):
    val=list(x)
    for op,args in circuit:
        if op=="const":y=args[0]
        elif op=="add":y=val[args[0]]+val[args[1]]
        elif op=="smul":y=args[0]*val[args[1]]
        elif op=="mul":y=val[args[0]]*val[args[1]]
        else:raise AssertionError(op)
        val.append(y%m)
    return val
def normal_form(circuit,u,outputs,m):
    t=sum(op=="mul" for op,args in circuit)
    r=1+u+t
    f=[]
    for i in range(u):
        v=[0]*r;v[1+i]=1;f.append(v)
    operands=[];g=0
    for op,args in circuit:
        if op=="const":v=[args[0]%m]+[0]*(r-1)
        elif op=="add":v=[(a+b)%m for a,b in zip(f[args[0]],f[args[1]])]
        elif op=="smul":v=[args[0]*a%m for a in f[args[1]]]
        elif op=="mul":
            a,b=f[args[0]],f[args[1]]
            assert not any(a[u+1+g:]) and not any(b[u+1+g:])
            operands.append((a,b))
            v=[0]*r;v[u+1+g]=1;g+=1
        f.append(v)
    return operands,[f[i] for i in outputs]
def dot(a,x,m):return sum(c*v for c,v in zip(a,x))%m
for i in range(150):
    m=rng.randrange(2,300);u=rng.randrange(1,5);circuit=[]
    for j in range(rng.randrange(10,60)):
        op=rng.choice(["const","add","add","smul","smul","mul"])
        k=u+j
        if op=="const":args=(rng.randrange(-10**12,10**12),)
        elif op=="smul":args=(rng.randrange(-10**12,10**12),rng.randrange(k))
        else: args=(rng.randrange(k),rng.randrange(k))
        circuit.append((op,args))
    outputs=rng.sample(range(u+len(circuit)),rng.randint(1,4))
    ops,forms=normal_form(circuit,u,outputs,m)
    for _ in range(6):
        x=[rng.randrange(m) for _ in range(u)]
        y=eval_circuit(circuit,x,m)
        U=[1]+x+[0]*len(ops)
        for g,(a,b) in enumerate(ops):
            U[1+u+g]=dot(a,U,m)*dot(b,U,m)%m
            stats["acyclic_unique_mul_results"]+=1
        assert [dot(f,U,m) for f in forms]==[y[k] for k in outputs]
        stats["circuit_input_matches"]+=1
    stats["normal_form_circuits"]+=1

def ps(a,x,m):
    d=len(a)-1;r=isqrt(d+1)
    if r*r<d+1:r+=1
    t=(d+1+r-1)//r
    powers=[1]
    for _ in range(r):powers.append(powers[-1]*x%m)
    Q=[]
    for j in range(t):
        Q.append(sum(a[i+r*j]*powers[i] for i in range(r) if i+r*j<=d)%m)
    v=0
    for c in Q[::-1]:v=(v*powers[r]+c)%m
    stats["ps_block_evaluations"]+=len(Q)
    return v

def powersums(N,d):
    S=[N]
    for k in range(1,d+1):
        n=N**(k+1)-sum(comb(k+1,j)*S[j] for j in range(k))
        q,r=divmod(n,k+1)
        assert r==0
        S.append(q)
    return S
for i in range(480):
    N=rng.randrange(1,92);m=rng.randrange(1,900)
    d=rng.randrange(0,85)
    P=[rng.randrange(-10**10,10**10) for _ in range(d+1)]
    if i%12==0:P[0]=-10**90+7
    if i%13==0:P=[0]*(d+1)
    l=rng.randrange(m);u=rng.randrange(l,m)
    rsum=0;cnt=0
    for x in range(N):
        residue=ps(P,x%m,m)
        truth=feval(P,x)%m
        assert residue==truth
        rsum+=residue
        cnt+=l<=residue<=u
        stats["ps_exact_residue_evaluations"]+=1
        if feval(P,x)<0:stats["negative_values"]+=1
    S=powersums(N,d)
    assert all(S[j]==sum(x**j for x in range(N)) for j in range(d+1))
    T=sum(a*b for a,b in zip(S,P))
    q,rem=divmod(T-rsum,m)
    assert rem==0 and q==sum(feval(P,x)//m for x in range(N))
    assert cnt==sum(l<=feval(P,x)%m<=u for x in range(N))
    stats["floor_and_interval_cases"]+=1
    stats["exact_powersum_values"]+=len(S)
print("PASS: all exact dense-transform, circuit normal-form and floor-sum checks")
for k,v in sorted(stats.items()):print(f"{k}: {v:,}")
