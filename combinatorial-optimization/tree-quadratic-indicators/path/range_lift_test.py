from fractions import Fraction as F
import random

# 7-coordinate lift basis squares t²,tp,p²,t,p,1,f.
def ident(n=7):
    return [[F(i==j) for j in range(n)] for i in range(n)]
def mm(A,B):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*B)] for row in A]
def mv(A,x):return [sum(a*b for a,b in zip(row,x)) for row in A]
def inv(A):
    n=len(A);v=[a+b for a,b in zip([r[:] for r in A],ident(n))]
    for i in range(n):
        j=next(j for j in range(i,n) if v[j][i])
        v[i],v[j]=v[j],v[i]
        z=v[i][i];v[i]=[x/z for x in v[i]]
        for j in range(n):
            if j!=i:
                z=v[j][i];v[j]=[a-z*b for a,b in zip(v[j],v[i])]
    return [r[n:] for r in v]
def mul(a,b):
    x,y,z=a;u,v,w=b
    return [x*u,x*v+y*u,y*v,x*w+z*u,y*w+z*v,z*w,F(0)]
def linear(l):
    return [F(0)]*3+list(l)+[F(0)]
def plus(*rows):return [sum(x) for x in zip(*rows)]
def sc(a,row):return [a*x for x in row]
def lift(K):
    A,B,E,G,L,D=K
    y=(A/B,-1/B,-E/B)
    z=(G*y[0]+B,G*y[1],G*y[2]+L)
    t=(F(1),F(0),F(0))
    f=[F(0)]*6+[F(1)]
    const=[F(0)]*5+[D,F(0)]
    vf=plus(f,sc(-A/2,mul(t,t)),sc(B,mul(t,y)),sc(E,linear(t)),
            sc(G/2,mul(y,y)),sc(L,linear(y)),const)
    return [mul(y,y),mul(y,z),mul(z,z),linear(y),linear(z),[F(0)]*5+[F(1),F(0)],vf]
def extract(M):
    u11,u12,u13=M[3][3:6]
    u21,u22,u23=M[4][3:6]
    B=-1/u12; A=B*u11;E=-B*u13;G=u22/u12;L=u23-G*u13
    p=-E
    values=mv(M,[F(0),F(0),p*p,F(0),p,F(1),F(0)])
    return A,B,E,G,L,values[6]
def comp(K1,K2):
    a,b,e,g,l,d=K1;A,B,E,G,L,D=K2;J=A-g
    return a-b*b/J,b*B/J,e+b*(l+E)/J,G+B*B/J,L+B*(l+E)/J,d+D+(l+E)**2/(2*J)
def run():
    rng=random.Random(1201);checks=0
    for rep in range(50):
        n=rng.randrange(2,11)
        w=[F(0)]+[F(rng.randrange(1,12),7) for _ in range(n-1)]
        q=[w[i]+(w[i+1] if i+1<n else 0)+F(rng.randrange(1,8),3) for i in range(n)]
        c=[F(rng.randrange(-10,11),3) for i in range(n)]
        lam=[F(rng.randrange(-5,12),7) for i in range(n)]
        K=[]
        for i in range(n):
            u=w[i] if i else F(1)
            K.append((q[i]/u**2,1/u,-c[i]/u,F(0),F(0),-lam[i]))
        M=[ident()]
        for k in K:M.append(mm(lift(k),M[-1]))
        MI=[inv(m) for m in M]
        for s in range(n):
            S=None
            for v in range(s+1,n+1):
                S=K[v-1] if S is None else comp(S,K[v-1])
                got=extract(mm(M[v],MI[s]))
                assert got==S,(rep,s,v,got,S)
                checks+=1
    print('PASS exact rational prefix lift vs Schur composition:',checks,'ranges')
if __name__=='__main__': run()
