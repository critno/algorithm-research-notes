"""Standalone positive-certificate check. Python 3.10+, standard library only."""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, permutations, product
from pathlib import Path
import gzip

# p, q and the ordinary arms left after removing the distinguished oriented edge
KERNELS = [
    (0,1,'0101'),
    (0,1,'010101'),
    (0,1,'01020212'),
    (1,0,'01020212'),
    (1,2,'01010202'),
    (0,1,'0102132323'),
    (0,2,'0101132323'),
    (0,1,'0203121323'),
]
DATA = []
for p,q,code in KERNELS:
    E=tuple((int(i),int(j)) for i,j in zip(code[::2],code[1::2]))
    n=1+max(max(e) for e in E)
    DATA.append((n,p,q,E))

def test(value, error='verification failed'):
    if not value:raise ValueError(error)

def conn(n,edges,deleted=-1):
    left=set(range(n))-{deleted}
    seen={left.pop()}
    while True:
        new=set()
        for a,b in edges:
            if a in seen and b in left:new.add(b)
            if b in seen and a in left:new.add(a)
        if not new:return not left
        seen.update(new)
        left-=new

def canon(n,p,q,E):
    def code(tail):
        num={v:i for i,v in enumerate((p,q)+tail)}
        return tuple(sorted(tuple(sorted((num[a],num[b]))) for a,b in E))
    return min(code(t) for t in permutations(set(range(n))-{p,q}))

def kernel_check():
    all_types=set()
    for t in (1,2):
        for n in range(2,2*t+1):
            for E in combinations_with_replacement(combinations(range(n),2),n+t):
                if any(sum(x in edge for edge in E)<3 for x in range(n)):continue
                if not all(conn(n,E,x) for x in range(-1,n)):continue
                for j,(p,q) in enumerate(E):
                    for a,b in [(p,q),(q,p)]:
                        all_types.add(canon(n,a,b,E[:j]+E[j+1:]))
    test(all_types=={canon(*K) for K in DATA} and len(all_types)==8,'kernel list')

def requests():
    req={}
    colors=[(1,-1),(2,-1),(1,0),(2,0),(2,1),(3,1)]
    for i,(n,p,q,E) in enumerate(DATA):
        R={0}
        R.update(1+x for x in range(n) if x not in (p,q) and conn(n,E,x))
        R.update(1+n+j for j in range(len(E)) if conn(n,E[:j]+E[j+1:]))
        for C in product(colors,repeat=len(E)):
            full=[e for e,(_,g) in zip(E,C) if g<0]
            if len(full)==n-1 and conn(n,full):req[i,C]=R.copy()
    return req

def short(l,g):
    pos=-1 if g<0 else g%2
    m=max(1,pos+1)
    return m+(l-m)%2,pos

def refinements(i,C,req):
    n,p,q,E=DATA[i]
    choices=[]
    for j,(u,v) in enumerate(E):
        A=[]
        for l in range(1,12):
            for gap in range(-1,l):
                if short(l,gap)!=C[j]:continue
                for x in (range(1,l) if req==1+n+j else [0]):
                    marks={-1,l,gap}
                    if x:marks.update([x-1,x])
                    if req==1+u:marks.add(0)
                    if req==1+v:marks.add(l-1)
                    order=sorted(marks)
                    if max(b-a for a,b in zip(order,order[1:]))<=3:
                        A.append((l,gap,x))
        test(A,'empty refinement')
        choices.append(A)
    for args in product(*choices):
        yield i,req,args

@lru_cache(None)
def setup(i,lengths):
    n,p,q,arms=DATA[i]
    nxt=n
    E=[]
    indices=[]
    for (a,b),l in zip(arms,lengths):
        chain=[a]+list(range(nxt,nxt+l-1))+[b]
        nxt+=l-1
        indices.append(tuple(range(len(E),len(E)+l)))
        E.extend(zip(chain,chain[1:]))
    E.extend([(p,nxt),(q,nxt)])
    m=len(E)
    full=(1<<m)-1
    trees=set()
    for missing in combinations(range(m),m-nxt):
        t=full-sum(1<<j for j in missing)
        if conn(nxt+1,[e for j,e in enumerate(E) if (t>>j)&1]):trees.add(t)
    return nxt,E,indices,trees

def verify(i,mode,args,path):
    n,p,q,arms=DATA[i]
    root,E,I,trees=setup(i,tuple(l for l,g,x in args))
    ordinary=(1<<(len(E)-2))-1
    U=ordinary+1 | ordinary
    for j,(_,gap,_) in enumerate(args):
        if gap>=0:U^=1<<I[j][gap]
    V=path[-1]
    test(path[0]==U and V>>(len(E)-2)==2,'endpoints')
    test(len(path)==len(trees) and set(path)==trees,'tree set')
    for s,t in zip(path,path[1:]):
        d=s^t
        test(d.bit_count()==2,'exchange')
        a=(d&-d).bit_length()-1
        b=d.bit_length()-1
        test((set(E[a])&set(E[b]))-{root},'strict pivot')
    def leaf(x):
        return sum((V>>j)&1 for j,e in enumerate(E[:-2]) if x in e)==1
    if mode<0:
        test(mode==-1 and not any(z for l,g,z in args))
        test(not ((path[1]&~U | path[-2]&~V)&ordinary),'first or last step')
        out={0}
        out.update(1+x for x in range(n) if x not in (p,q) and leaf(x))
        for j,(_,g,_) in enumerate(args):
            if any(not ((V>>e)&1) and (g<0 or pos==g) for pos,e in enumerate(I[j])):
                out.add(1+n+j)
        return out
    if mode:
        if mode<=n:target=mode-1
        else:
            j=mode-1-n
            z=args[j][2]
            test(1<=z<args[j][0])
            target=E[I[j][z]][0]
        test(leaf(target),'requested leaf')

def main():
    kernel_check()
    req=requests()
    raw=len(req)
    demand=sum(map(len,req.values()))
    fine=set()
    cnt=states=0
    with gzip.open(Path(__file__).with_name('base_certificates.gz'),'rt') as f:
        for line in f:
            i,mode,*words=map(int,line.split())
            test(0<=i<len(DATA) and mode>=-1)
            m=3*len(DATA[i][-1])
            args=tuple(zip(words[:m:3],words[1:m:3],words[2:m:3]))
            path=words[m:]
            cnt+=1
            states+=len(path)
            cover=verify(i,mode,args,path)
            if mode<0:
                key=(i,tuple((l,g) for l,g,x in args))
                test(req[key]&cover,'redundant')
                req[key]-=cover
            else:
                test((i,mode,args) not in fine)
                fine.add((i,mode,args))
    required=set()
    for (i,C),left in req.items():
        for mode in left:
            required.update(refinements(i,C,mode))
    test(fine==required,'refinement list')
    print(len(DATA),'oriented kernels,',raw,'starts,',demand,'requests')
    print(sum(map(len,req.values())),'expanded requirements,',len(fine),'expanded paths')
    print('OK:',cnt,'paths,',states,'states,',states-cnt,'strict pivots')
if __name__=='__main__':main()
