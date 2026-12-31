from itertools import product

def ed(a,b):
    p=list(range(len(b)+1))
    for i,ai in enumerate(a,1):
        q=[i]
        for j,bj in enumerate(b,1):
            q.append(min(p[j]+1,q[-1]+1,p[j-1]+(ai!=bj)))
        p=q
    return p[-1]

def recover(n,s):
    alpha=('01'*n)[:n]
    queries=[alpha[:t]+str(1-int(alpha[t-1]))*(n-t//2) for t in range(1,n)]
    assert all(len(q)<=3*n//2 for q in queries)
    c0=n-ed('0'*n,s); c1=n-ed('1'*n,s); m=c0+c1
    def solve(ds):
        W=[c1,c0]; prefix=''
        for t,(q,d) in enumerate(zip(queries,ds),1):
            W.append(len(q)-d)
            v=W[t+1]-W[t-1]
            assert v in (0,1)
            if v: prefix+=alpha[t-1]
        return prefix
    p=solve(ed(q,s) for q in queries)
    z=solve(ed(q[::-1],s) for q in queries)[::-1]
    gap=m-len(p)-len(z)
    if gap<=0:
        rem=m-len(p)
        return p+z[-rem:] if rem else p
    ones=c1-(p+z).count('1')
    assert 0<=ones<=gap
    assert gap<=1 or (gap==2 and ones==2)
    return p+'0'*(gap-ones)+'1'*ones+z

if __name__=='__main__':
    total=0
    for n in range(1,11):
        num=0
        for m in range(n+1):
            for bits in product('01',repeat=m):
                s=''.join(bits)
                assert recover(n,s)==s,(n,s)
                num+=1
        total+=num
        print(n,num)
    print('PASS',total)
