import random
from check_realtime_convolution import poly

def geomtest():
    rng=random.Random(260231); cnt=0
    for p,lam in [(17,3),(101,2),(65537,3)]:
        for n in [1,2,3,5,8,12,16,20,31]:
            if len(set(pow(lam,j,p) for j in range(n)))!=n: continue
            D=[1]
            for j in range(1,n): D.append(D[-1]*(pow(lam,j,p)-1)%p)
            iD=[pow(a,-1,p) for a in D]
            chirp=[pow(lam,j*(j-1)//2,p) for j in range(2*n)]
            S=iD; R=[1] # reciprocal by recurrence (mathematical fast Newton in proof)
            for j in range(1,n): R.append(-sum(S[i]*R[j-i] for i in range(1,j+1))%p)
            for _ in range(8):
                f=[rng.randrange(p) for _ in range(n)]
                y=[sum(a*pow(lam,i*j,p) for i,a in enumerate(f))%p for j in range(n)]
                for j in range(n):
                    assert y[j]==sum(a*chirp[i+j]*pow(chirp[i]*chirp[j],-1,p) for i,a in enumerate(f))%p
                c=poly([y[j]*iD[j]%p for j in range(n)],R,p)[:n]
                c=[a*pow(chirp[i],-1,p)%p for i,a in enumerate(c)]
                ff=[iD[r]*sum(c[i]*D[i]*(-1)**(i-r)*chirp[i-r]*iD[i-r] for i in range(r,n))%p for r in range(n)]
                assert ff==f;cnt+=1
    return cnt

def chunktest():
    rng=random.Random(261231);count=0
    for p,D,mod in [(2,8,[1,1,0,1,1,0,0,0,1]),(3,4,[2,1,0,0,1]),(5,3,[1,1,0,1])]:
        def mult(a,b):
            z=poly(a,b,p)
            z += [0]*(2*D-1-len(z))
            for d in range(2*D-2,D-1,-1):
                r=z[d];z[d]=0
                for i in range(D):z[d-D+i]=(z[d-D+i]-r*mod[i])%p
            return z[:D]
        def add(a,b): return [(x+y)%p for x,y in zip(a,b)]
        C=2; positions=list(range(0,D,C))
        from itertools import product
        table={}
        for i in positions:
            for j in positions:
                for A in product(range(p),repeat=min(C,D-i)):
                    for B in product(range(p),repeat=min(C,D-j)):
                        aa=[0]*D;bb=[0]*D;aa[i:i+len(A)]=A;bb[j:j+len(B)]=B
                        table[i,j,A,B]=mult(aa,bb)
        for r in range(100):
            a=[rng.randrange(p) for _ in range(D)];b=[rng.randrange(p) for _ in range(D)];z=[0]*D
            for i in positions:
                for j in positions: z=add(z,table[i,j,tuple(a[i:i+C]),tuple(b[j:j+C])])
            assert z==mult(a,b);count+=1
    return count
if __name__=='__main__': print(f'Geometric evaluation + Newton interpolation cases {geomtest()}; binary chunk extension products {chunktest()}; PASS')
