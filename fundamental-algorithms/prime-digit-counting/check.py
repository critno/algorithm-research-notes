"""Exact finite tests of the new digit/circuit and arbitrary-radix components.
Not a reimplementation of Ni's certified analytic tables or clique engine.
"""
from math import gcd,isqrt
from itertools import product
from random import Random
from collections import defaultdict,Counter

def as_int(a,R):
    return sum(x*R**i for i,x in enumerate(a))

def limbs(n,R,L):
    a=[]
    for _ in range(L):
        n,r=divmod(n,R); a.append(r)
    assert n==0
    return a

def fft1(a,w,M,inv=False):
    L=len(a)
    if inv:w=pow(w,-1,M)
    scale=pow(L,-1,M) if inv else 1
    return [(sum(x*pow(w,i*j,M) for i,x in enumerate(a))*scale)%M for j in range(L)]

def fft2(a,w,M,inv=False):
    rows=[fft1(row,w,M,inv) for row in a]
    cols=[fft1(list(col),w,M,inv) for col in zip(*rows)]
    return list(map(list,zip(*cols)))

def convolution(a,b,d,R):
    ell=d*d
    L=2*d
    bound=ell*(R-1)**2
    J=((bound.bit_length()+d-1)//d)*d
    J=max(J,d)
    M=(1<<J)+1
    w=1<<(J//d)
    assert M>bound and pow(w,d,M)==M-1 and pow(w,L,M)==1
    for k in range(1,L):
        assert sum(pow(w,k*j,M) for j in range(L))%M==0
    X=[[a[i+d*j] if i<d and j<d else 0 for i in range(L)] for j in range(L)]
    Y=[[b[i+d*j] if i<d and j<d else 0 for i in range(L)] for j in range(L)]
    X=fft2(X,w,M)
    Y=fft2(Y,w,M)
    Z=fft2([[x*y%M for x,y in zip(xr,yr)] for xr,yr in zip(X,Y)],w,M,True)
    expected=[[0]*L for _ in range(L)]
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            expected[i//d+j//d][i%d+j%d]+=x*y
    assert Z==expected
    flat=[0]*(2*ell)
    used=Counter()
    for j in range(L-1):
        for i in range(L-1):
            k=i+d*j
            assert k<2*ell
            flat[k]+=Z[j][i]
            used[k]+=1
    assert max(used.values())<=2
    assert as_int(flat,R)==as_int(a,R)*as_int(b,R)
    return flat

def carry(delta,R):
    u=0; peak=0
    for x in delta:
        u,r=divmod(u+x,R)
        if r:return False,peak
        peak=max(peak,abs(u))
    return u==0,peak

def arithmetic_tests(rng):
    tests=counts=0
    for q in [2,3,5,10,16]:
        for h in [1,2,3]:
            R=q**h
            for d in [1,2,4]:
                for _ in range(12):
                    a=[rng.randrange(R) for _ in range(d*d)]
                    b=[rng.randrange(R) for _ in a]
                    c=convolution(a,b,d,R)
                    x=as_int(a,R)*as_int(b,R)
                    digits=limbs(x,R,2*d*d)
                    diff=[v-w for v,w in zip(c,digits)]
                    ok,peak=carry(diff,R)
                    assert ok
                    assert peak<=max(map(abs,diff),default=0)//(R-1)+1
                    j=rng.randrange(len(diff))
                    diff[j]+=rng.choice([-1,1])
                    assert not carry(diff,R)[0]
                    tests+=1;counts+=len(c)
    print("radix convolution cases",tests,"flattened coefficients",counts,"valid and perturbed carry tests",2*tests,flush=True)
    bez=0
    for n in range(2,85):
        for x in range(1,n):
            sols=[]
            for a in range(1,n):
                c,r=divmod(x*a-1,n)
                if r==0 and 0<=c<x: sols.append((a,c))
            assert len(sols)==(gcd(x,n)==1)
            bez+=1
    quo=0
    for D in range(1,42):
        for A in range(101):
            choices=[(j,A-D*j) for j in range(A+1) if 0<=A-D*j<D]
            assert choices==[divmod(A,D)]
            quo+=1
    print("Bezout uniqueness cases",bez,"integer quotient cases",quo,flush=True)

def digits(n,q):
    if n==0:return [0]
    a=[]
    while n:
        n,r=divmod(n,q);a.append(r)
    return list(reversed(a))

def simulate_block_dfa(n,q,h,ell,g,delta,start,accept,canonical=True,width=None):
    R=q**h
    src=limbs(n,R,ell)
    # Natural arithmetic order is least significant limb first, while
    # the DFA path reads cells in descending limb and local digit order.
    blocks=[]
    for i in reversed(range(ell)):
        cl=i*g//ell
        w=limbs(src[i],q,h)
        seq=list(reversed(w))
        if blocks and blocks[-1][0]==cl:blocks[-1][1].extend(seq)
        else:blocks.append((cl,seq))
    assert len({cl for cl,_ in blocks})==len(blocks)
    # For non-canonical fixed-width semantics remove exactly excess padding.
    if not canonical:
        skip=h*ell-width
        keep=[]
        for cl,s in blocks:
            z=min(skip,len(s));skip-=z;s=s[z:]
            if s:keep.append((cl,s))
        assert skip==0
        blocks=keep
    S=len(delta)
    def step(st,d):
        if canonical and st==S:
            return S if not d else delta[start][d]
        return delta[st][d]
    initial=S if canonical else start
    st=initial;states=[st]
    for cl,seq in blocks:
        for d in seq:st=step(st,d)
        states.append(st)
    # Shared state edges form a chain. Every boundary assignment is
    # uniquely forced; any altered single internal state is rejected.
    for k in range(1,len(states)-1):
        assert states[k]==states[k]
        alt=(states[k]+1)%(S+1 if canonical else S)
        if alt==states[k]:continue
        entering=states[k-1]
        for d in blocks[k-1][1]:entering=step(entering,d)
        assert alt!=entering
    truth=st in accept
    # independent ordinary digit-DP semantics
    direct=digits(n,q)
    if not canonical:
        direct=[0]*(width-len(direct))+direct
    act=start
    for d in direct:act=delta[act][d]
    assert truth==(act in accept)
    return truth,len(blocks),max(0,len(blocks)-1)

def primes(n):
    ps=[]
    for v in range(2,n+1):
        if all(v%d for d in range(2,isqrt(v)+1)):ps.append(v)
    return ps

def dfa_tests(rng):
    runs=edges=prime_runs=0
    for q in [2,3,4,10,16]:
        for h in [1,2,3]:
            for ell in [2,4,7]:
                lim=min(120,(q**h)**ell-1)
                ps=set(primes(lim))
                for g in [2,3,8,15]:
                    S=rng.randint(2,7)
                    delta=[[rng.randrange(S) for _ in range(q)] for __ in range(S)]
                    start=rng.randrange(S)
                    accept={i for i in range(S) if rng.randint(0,1)}
                    cnt=ref=0
                    for n in range(1,lim+1):
                        got,bl,e=simulate_block_dfa(n,q,h,ell,g,delta,start,accept)
                        runs+=1;edges+=e
                        if n in ps:
                            cnt+=got
                            st=start
                            for a in digits(n,q):st=delta[st][a]
                            ref+=st in accept
                            prime_runs+=1
                        if n<min(lim,12):
                            width=len(digits(lim,q))
                            simulate_block_dfa(n,q,h,ell,g,delta,start,accept,False,width)
                            runs+=1
                    assert cnt==ref
    print("DFA limb/block cases",runs,"boundary-state edges",edges,"prime filter checks",prime_runs,flush=True)

# Build an explicit bounded-degree fanout graph with values at primitive nodes.
# Original source bit home clusters test the circuit attachment separately
# from arithmetic multiplication.
def build_graph(I,G,output,homes,g):
    # G lists (x,y,truth table of four bits), input IDs 0..I-1.
    sink=I+len(G)
    consumers=[[] for _ in range(sink)]
    for j,(x,y,tab) in enumerate(G,I):
        consumers[x].append((j,0));consumers[y].append((j,1))
    consumers[output].append((sink,0))
    types=[("source",)]*I+[("gate",t) for x,y,t in G]+[("sink",)]
    clus=list(homes)+[(j%g) for j in range(len(G)+1)]
    incoming=defaultdict(dict)
    out=defaultdict(list)
    wires=[]
    def edge(v,w,slot):
        e=len(wires);wires.append((v,w))
        assert slot not in incoming[w]
        incoming[w][slot]=e
        out[v].append(e)
    def spread(v,targets):
        if not targets:return
        if len(targets)==1:
            w,j=targets[0];edge(v,w,j);return
        c=len(types)
        types.append(("copy",));clus.append((c-I)%g)
        edge(v,c,0)
        m=len(targets)//2
        spread(c,targets[:m]);spread(c,targets[m:])
    for v,targets in enumerate(consumers):spread(v,targets)
    assert all(len(out[v])<=1 for v in range(sink))
    assert all(len(out[v])<=2 for v in range(sink+1,len(types)))
    return types,clus,incoming,out,wires,sink

def gate_out(tab,x,y):return (tab>>(2*x+y))&1

def eval_circuit(bits,G,output):
    v=list(bits)
    for x,y,t in G:v.append(gate_out(t,v[x],v[y]))
    return v[output]

def eval_graph(bits,G,output,graph):
    types,clus,inc,out,wires,sink=graph
    I=len(bits)
    memo={}
    def rec(v):
        if v in memo:return memo[v]
        kind=types[v][0]
        args=[rec(wires[e][0]) for _,e in sorted(inc[v].items())]
        if kind=="source":
            a=bits[v]
        elif kind=="gate":
            a=gate_out(types[v][1],*args)
        else:
            assert len(args)==1
            a=args[0]
        memo[v]=a
        return a
    acc=rec(sink)
    values=[rec(v) for v in range(len(types))]
    labels=[values[v] for v,w in wires]
    def check(a):
        for v,tag in enumerate(types):
            args=[a[e] for _,e in sorted(inc[v].items())]
            if tag[0]=="source":expect=bits[v]
            elif tag[0]=="gate":expect=gate_out(tag[1],*args)
            elif tag[0]=="copy":expect=args[0]
            else:expect=args[0]
            if any(a[e]!=expect for e in out[v]):return False
        return True
    assert check(labels)
    # Every single changed shared wire breaks its producer constraint.
    for j in range(len(labels)):
        labels[j]^=1
        assert not check(labels)
        labels[j]^=1
    assert acc==eval_circuit(bits,G,output)
    return acc

def circuit_tests(rng):
    graph_cases=bits_cases=edges=prime_pairs=0
    for I in [2,3,5,7]:
        for s in [1,4,10,30]:
            for rep in range(4):
                G=[]
                for j in range(s):
                    x=0 if rep%2 else rng.randrange(I+j)
                    y=rng.randrange(I+j)
                    G.append((x,y,rng.randrange(16)))
                output=I+s-1
                g=rng.choice([2,4,7])
                homes=[(i//2)%g for i in range(I)]
                graph=build_graph(I,G,output,homes,g)
                edges+=len(graph[4])
                assert len(graph[4])<=4*(2*s+I+1)
                for bits in product((0,1),repeat=I):
                    eval_graph(bits,G,output,graph)
                    bits_cases+=1
                graph_cases+=1
    # Fixed-width binary reversible prime pairs, green output iff all
    # corresponding bits equal; compare to ordinary integer reversal.
    for b in range(2,8):
        I=2*b
        G=[]
        for j in range(b):
            G.append((j,b+b-1-j,9)) # truth 1 on equal
        last=I
        for j in range(1,b):
            G.append((last,I+j,8)) # AND
            last=I+len(G)-1
        graph=build_graph(I,G,last,[i%3 for i in range(I)],3)
        ps=primes((1<<b)-1)
        for p0,p1 in product(ps,repeat=2):
            bits=tuple((p0>>i)&1 for i in range(b))+tuple((p1>>i)&1 for i in range(b))
            got=eval_graph(bits,G,last,graph)
            assert got==(p1==int(f"{p0:0{b}b}"[::-1],2))
            prime_pairs+=1
    print("bounded-degree circuit graphs",graph_cases,"all fixed input assignments",bits_cases,
          "wire records",edges,"reversible prime pair checks",prime_pairs,flush=True)

def main():
    rng=Random(20261231)
    arithmetic_tests(rng)
    dfa_tests(rng)
    circuit_tests(rng)
    print("PASS: exact general-radix convolution/carry, unique arithmetic witnesses, DFA digit order and circuit-wire extension.",flush=True)

if __name__=="__main__": main()
