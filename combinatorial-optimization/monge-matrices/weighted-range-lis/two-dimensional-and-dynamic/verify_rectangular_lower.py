import random
def instance(A,v,M):
 R=len(A);C=len(v);H=3*R+1;K=(R+C+1)*(M+1);off=R*(2*C+1)+C+1
 P=[];L=[];RR=[]
 for j in range(R):
  L.append((j*(2*C+1)+1,R-j,1));P.append(L[-1])
  for i in range(C):
   P.append((j*(2*C+1)+i+2,i*H+2*R+j+1,K*(R-j)))
   P.append(((j+1)*(2*C+1)-i,i*H+2*R-j,K*(R-j)+A[j][i]))
  RR.append((off+(j+1)*(C+1),C*H+2*R-j,1));P.append(RR[-1])
  for i in range(C):
   P.append((off+j*(C+1)+i+1,(i+1)*H+j+1,K*(j+1)))
 for i in range(C):P.append((off-i,(i+1)*H,v[i]))
 assert len(set(x for x,y,w in P))==len(P)
 assert len(set(y for x,y,w in P))==len(P)
 P.sort()
 return P,L,RR,K
def best(P,l,r):
 F=[]
 for x,y,w in P:
  if l<=x<=r:F.append((y,w+max([v for yy,v in F if yy<y]+[0])))
 return max([v for y,v in F]+[0])
rng=random.Random(2712);cnt=0
for z in range(8000):
 R=rng.randrange(1,9);C=rng.randrange(1,9);M=rng.randrange(0,30)
 A=[[rng.randrange(M+1) for i in range(C)]for j in range(R)];v=[rng.randrange(M+1) for _ in range(C)]
 P,L,RR,K=instance(A,v,M)
 for j in range(R):
  got=best(P,L[j][0],RR[R-1-j][0])
  want=K*((R-j)*(C-1)+(R-j)*(R-j+1))+2+max(A[j][i]+v[i] for i in range(C))
  assert got==want,(R,C,M,j,got,want,P)
  cnt+=1
print('8000 rectangular gadgets,',cnt,'queries, all passed')
