import itertools, random
def bp(s):
    p=[0]*len(s); count=0
    for i in range(1,len(s)):
        j=p[i-1]
        while j and s[j]!=s[i]: j=p[j-1]
        if s[j]==s[i]: j+=1
        p[i]=j
        count+=j>0
    return count
def case(a,v):
    m=len(a); d=m.bit_length()
    def w(i,b):
        E=''.join('1'+x for x in f'{i:0{d}b}')
        return '0001'+E+'1'+str(b)+'1'
    marker=''; pos={}
    for i in range(1,m+1):
        for b in (0,1):
            pos[i,b]=len(marker)
            marker+=w(i,b)+'1'
    cols=[''.join(w(i+1 if a[i][j] else 0,1) for i in range(m)) for j in range(m)]
    text=marker+''.join(cols[j] for j in range(m) if v[j])
    for i in range(1,m+1):
        out=[]
        for b in (0,1):
            l=pos[i,b]
            out.append(bp(text[l:])-bp(marker[l:]))
        want=2*sum(a[i-1][j]*v[j] for j in range(m))
        assert out[1]-out[0]==want,(a,v,i,out,want)
    return m
count=0
for m in range(1,4):
    for bits in itertools.product(range(2),repeat=m*m):
        a=[bits[i*m:(i+1)*m] for i in range(m)]
        for v in itertools.product(range(2),repeat=m):
            count+=case(a,v)
rng=random.Random(20261227)
for _ in range(500):
    m=rng.randrange(1,32); a=[[rng.randrange(2) for j in range(m)] for i in range(m)]
    v=[rng.randrange(2) for j in range(m)]
    count+=case(a,v)
print('PASS row-query pairs:',count)
