"""Check the finite core for the marked transition in a circular ladder."""
from itertools import product

def require(ok):
    if not ok:
        raise ValueError("invalid path for the marked circular ladder")

def verify(n, a, b, r):
    A = [set(((v//n)*n+(v-1)%n, (v//n)*n+(v+1)%n, (v+n)%(2*n))) for v in range(2*n)]
    target = b+n
    for i, j in [(r,0),(0,r),(r,1),(1,r)]+([(1,1)] if r==0 else []):
        u,v=i,n+j
        if a==u and target==v:
            continue
        # A new degree-2 vertex forces a separate crossing, even if u,v were adjacent.
        dummy=2*n
        G=[l.copy() for l in A]+[{u,v}]
        G[u].add(dummy)
        G[v].add(dummy)
        seen={a}
        path=[a]
        def rec():
            x=path[-1]
            if len(path)==2*n+1:
                return x==target
            if x==target:
                return False
            cand=G[x]-seen
            for z in sorted(cand,key=lambda z:(len(G[z]-seen),z)):
                if z==target and len(path)<2*n:
                    continue
                seen.add(z)
                path.append(z)
                if all((len(G[y]-seen)+(z in G[y])>=(1 if y==target else 2)) for y in range(2*n+1) if y not in seen) and rec():
                    return True
                seen.remove(z)
                path.pop()
            return False
        if rec():
            require(set(path)==set(range(2*n+1)) and len(path)==2*n+1)
            require(path[0]==a and path[-1]==target)
            pos=path.index(dummy)
            require({path[pos-1], path[pos+1]}=={u,v})
            for x,y in zip(path,path[1:]):
                if dummy in (x,y):
                    continue
                require((x//n==y//n and (x-y)%n in (1,n-1)) or (x%n==y%n and x!=y))
            return True
    return False

def main():
    total=0
    for n in range(3,14):
        cnt=0
        for a,b,r in product(range(n), repeat=3):
            if r==1 or (r!=0 and (a==r or b==r)):
                continue
            marks = sorted({a,b,r,0,1})+[n]
            if max(y-x for x,y in zip(marks,marks[1:]))>3:continue
            if not verify(n,a,b,r):
                raise RuntimeError((n,a,b,r))
            cnt+=1
        print(n, cnt, flush=True)
        total+=cnt
    require(total==899)
    print("verified",total,"marked prism paths")
if __name__ == '__main__':
    main()
