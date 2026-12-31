from check import stream,naive,product,Random,defaultdict

def grouped(H,L,K,J,mask,s):
    # raw H: K×J, raw L transposed: J×K; compute masked row/col prefix product
    if J==0:return [0]*len(mask)
    if J>=K:
        out=[0]*len(mask)
        for f in range(0,J,K):
            A=[(i,j-f,v)for i,j,v in H if f<=j<f+K]
            B=[(i-f,j,v)for i,j,v in L if f<=i<f+K]
            out=[x+y for x,y in zip(out,stream(A,B,K,s,mask,True))]
        return out
    def groups(A):
        cur=[0]*J;out=[];row=defaultdict(list)
        for i,j,v in A:row[i].append((j,v))
        for f in range(0,K,J):
            local=[(0,j,v)for j,v in enumerate(cur)if v]
            for i in range(f,min(K,f+J)):
                for j,v in row[i]:local.append((i-f,j,v));cur[j]+=v
            out.append(local)
        return out
    Lg=groups(H);Rg=groups([(j,i,v)for i,j,v in L]);masks=defaultdict(list);out=[None]*len(mask)
    for k,(i,j) in enumerate(mask):masks[i//J,j//J].append((k,i%J,j%J))
    for (a,b),M in masks.items():
        w=stream(Lg[a],[(j,i,v)for i,j,v in Rg[b]],J,s,[(i,j)for k,i,j in M],True)
        for (k,i,j),v in zip(M,w):out[k]=v
    return out

def triangles(n,E,D,s):
    adj=[set()for _ in range(n)];out={e:0 for e in E}
    for u,v in E:adj[u].add(v);adj[v].add(u)
    light={u for u in range(n)if len(adj[u])<=D};hi=sorted(set(range(n))-light);ix={u:i for i,u in enumerate(hi)}
    for u in light:
        a=sorted(adj[u])
        for i,v in enumerate(a):
            for w in a[i+1:]:
                if w in adj[v] and all(z>=u or z not in light for z in (v,w)):
                    for e in [(u,v),(u,w),(v,w)]:out[tuple(sorted(e))]+=1
    high=[(u,v)for u,v in E if u in ix and v in ix];A=[(ix[u],ix[v],1)for u in hi for v in adj[u]if v in ix]
    if high:
        for e,v in zip(high,stream(A,A,len(hi),s,[(ix[u],ix[v])for u,v in high])):out[e]+=v
    assert out=={(u,v):len(adj[u]&adj[v])for u,v in E}
    return len(E)

def main():
    rng=Random(102405);nq=0;gcnt=0;tcnt=0
    for it in range(500):
        K=rng.randrange(1,14);J=rng.randrange(1,14);s=rng.randrange(2,7)
        H=[(rng.randrange(K),rng.randrange(J),rng.randrange(-4,5))for _ in range(rng.randrange(K*J+1))];L=[(rng.randrange(J),rng.randrange(K),rng.randrange(-4,5))for _ in range(rng.randrange(K*J+1))];M=[(rng.randrange(K),rng.randrange(K))for _ in range(rng.randrange(K*K+1))]
        assert grouped(H,L,K,J,M,s)==naive(H,L,max(K,J),M,True);nq+=len(M);gcnt+=1
    for n in range(2,13):
        for _ in range(150):
            E=[(u,v)for u in range(n)for v in range(u+1,n)if rng.randrange(3)==0];tcnt+=triangles(n,E,rng.randrange(n),rng.randrange(2,6))
    print('rectangular grouped cases',gcnt,'masked entries',nq,'random all-edge triangle count edges',tcnt,'all pass')
if __name__=='__main__':main()
