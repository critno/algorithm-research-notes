"""Exact rational certificate for the ordinary SGP bound. Python 3.9+.
No external packages. Run without -O. Printed decimals are for readability only.
"""
from fractions import Fraction as Q
from math import comb

A, G, L = Q(13161, 10000), Q(136427, 100000), 24
RATIO = G/A
DEN = 10**7
INNER = Q(159745, 100000)
TARGET = Q(15975, 10000)

def local_check():
    # s=0,2,3 means no loop, exact-two loop, or higher frequency loop.
    assert 1 < RATIO and RATIO**3 < 2 and 2*3**3 < 4**3
    assert 16**6 * 2**(5*64) < G**(12*64)
    cases = 0
    worst = Q(0)
    for d in range(1,64):
        M, J = d//2, (d-3)//2
        sums = [[sum(comb(m,i) for i in range(min(m,t)+1))
                 for t in range(-4, M+1)] for m in range(d+1)]
        def B(m,t):
            return sums[m][t+4]
        bounds = [A**(2*d-j)*G**j for j in range(2*d+1)]
        for s in (0,2,3):
            for m in range(2*((d-s)//2)+1):
                for h in range(m+1):
                    j = 2*m+h+2*s
                    if j > 2*d:
                        continue
                    k = max(0,m-h-M)
                    assert 2*k <= m-h
                    z = 3**k * 2**(m-2*k)
                    upper = min(z,B(m,M)) + 3*B(h,J)
                    if s:
                        upper += 3*min(z,B(m,M-2)) + 2*B(h,min(M-2,J))
                    if s==3:
                        upper += 7*B(h,J-2)
                    assert upper <= bounds[j], (d,s,m,h,j,upper)
                    rel = upper/bounds[j]
                    if rel > worst:
                        worst, case = rel,(d,s,m,h,j,upper)
                    cases += 1
    print(f"Local inequalities: {cases} passed, d=1..63. Tail d>=64 passed.")
    print(f"Max ratio {float(worst):.12f}, (d,s,m,h,j,upper) = {case}")

def gap(i):
    return Q(1) if i<2 else A*G**(i-2)

def strip(n,cap,w):
    # A gap followed by a first marked block and a shorter strip, or just a gap.
    f = []
    for i in range(n+1):
        f.append(gap(i)+sum(gap(j)*w[k]*f[i-j-k]
                  for k in range(4,min(i,cap)+1) for j in range(i-k+1)))
    return f[n]

def weights(limit=L):
    w, v = {}, {}
    for i in range(4,limit+1):
        v[i] = strip(i,i-2,w)
        lo,hi = 0,DEN
        while hi-lo>1:
            mid=(lo+hi)//2
            u=Q(mid,DEN)
            if 2*u+u*u/v[i] >= 1:
                hi=mid
            else:
                lo=mid
        w[i]=Q(hi,DEN)
        assert 3*w[i]>=1 and 2*w[i]+w[i]**2/v[i]>=1
    return w,v

def product(r,w):
    x=1/r
    return (1+x+A*x*x/(1-G*x))*(sum(w[i]*x**i for i in w)+x**(len(w)+4)/(1-x))

def main():
    if not __debug__:
        raise SystemExit("Re-run without Python -O.")
    local_check()
    w,v=weights()
    for i,t in w.items():
        print(f"l={i:2}   v={float(v[i]):.10f}   weight={float(t):.7f}")
    assert 1<G<INNER<TARGET
    assert product(INNER,w)<1
    print(f"Product at {float(INNER):.5f} = {float(product(INNER,w)):.12f} < 1.")
    print(f"Product at {float(TARGET):.5f} = {float(product(TARGET,w)):.12f} < 1.")
    lo,hi=Q(1597,1000),INNER
    assert product(lo,w)>1
    for _ in range(32):
        mid=(lo+hi)/2
        if product(mid,w)>1:
            lo=mid
        else:
            hi=mid
    print(f"Root ~ {float(hi):.12f}. O*({float(TARGET):.4f}^n) after subexponential overhead.")
    def original(r):
        return (r-1/(r*(r-1)))**3
    assert original(Q(1872257219626,10**12)) < 2 < original(Q(1872257219628,10**12))
    print("Original root in (1.872257219626, 1.872257219628).")

if __name__=='__main__':
    main()
