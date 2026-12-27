"""Small-input executable model and independent exhaustive checks (Python 3.9+).

This version deliberately materializes lists and tables, to check invariants at
every small search node. It is not the rolling-memory implementation in the note.
An input is a nonempty Python str, one Unicode code point per symbol.
"""
from itertools import combinations, product
from math import isqrt
from collections import Counter, defaultdict
from functools import lru_cache
from certificate import Q, L, gap, weights
W, V = weights()

def subsets(xs):
    xs=tuple(xs)
    for i in range(len(xs)+1):
        yield from combinations(xs,i)

def evaluate(t,d):
    """Return the total size and a dictionary mapping strings to token tuples."""
    rules={}
    for u in sorted(d,key=lambda x:(len(x),x))+[t]:
        dp=[()]+[None]*len(u)
        for i in range(len(u)):
            for j in range(i+1,len(u)+1):
                if j==i+1 or u[i:j] in rules:
                    if dp[j] is None or len(dp[j])>len(dp[i])+1:
                        dp[j]=dp[i]+(u[i:j],)
        rules[u]=dp[-1]
    return sum(map(len,rules.values())),rules

def oracle(t):
    """Enumerate all subsets of repeated factors. No pruning on grammar shape.
    Compute each parsing cost independently by enumerating possible last pieces.
    """
    words=sorted({t[i:j] for i in range(len(t)) for j in range(i+2,len(t)+1)
                  if t.find(t[i:j],i+1)!=-1},key=lambda x:(len(x),x))
    @lru_cache(None)
    def cost(u,parts):
        if not u:
            return 0
        return 1+min([cost(u[:-1],parts)]+[cost(u[:-len(v)],parts)
                      for v in parts if u.endswith(v)])
    def visit(i,d,paid,best):
        if paid>=best:
            return best
        if i==len(words):
            return min(best, paid+cost(t,d))
        v=words[i]
        best=visit(i+1,d,paid,best)
        return visit(i+1,d+(v,),paid+cost(v,d),best)
    ans=visit(0,(),0,len(t))
    cost.cache_clear()
    return ans

# Segments are disjoint half-open intervals (left,right,cap), never merged.
def occurrences(t,pieces,k):
    occ=defaultdict(list)
    for left,right,cap in pieces:
        if k<=cap:
            for i in range(left,right-k+1):
                if k<len(t):
                    occ[t[i:i+k]].append(i)
    return occ

def isolate(pieces,marks):
    """marks = (position,length,reopen). A reopened block keeps both cuts."""
    result=[]
    for l,r,c in pieces:
        p=l
        for start,k,reopen in sorted(marks):
            if l<=start<r:
                assert p<=start and start+k<=r and k<=c
                if start>p:
                    result.append((p,start,c))
                if reopen:
                    result.append((start,start+k,k-2))
                p=start+k
        if p<r:
            result.append((p,r,c))
    return tuple(result)

def potential(t,pieces,allowed):
    ans=Q(1)
    for left,right,cap in pieces:
        f={right:Q(1)}
        for i in range(right-1,left-1,-1):
            f[i]=gap(right-i)
            for j in range(i,right-3):
                for k in range(4,min(cap,right-j)+1):
                    if t[j:j+k] in allowed:
                        f[i]+=gap(j-i)*W[k]*f[j+k]
        ans*=f[left]
    return ans

def last_layer(t,pieces,stats):
    bi=occurrences(t,pieces,2)
    tri=occurrences(t,pieces,3)
    pairs=sorted(u for u in bi if len(bi[u])>=3)
    triples=sorted(u for u in tri if len(tri[u])>=2)
    stats["loop_candidates"]+=sum(u[:2]==u[1:] for u in triples)
    def accept(selected):
        inc=Counter()
        high=defaultdict(lambda:True)
        ports=set()
        for u in selected:
            if len(u)==3:
                for offset in (0,1):
                    p=u[offset:offset+2]
                    inc[p]+=1
                    if len(tri[u])==2:
                        high[p]=False
                        if u[:2]!=u[1:]:
                            for start in tri[u]:
                                at=start+offset
                                if at in ports:
                                    return False
                                ports.add(at)
        return all((2*z+3*(p in selected)<=len(bi[p])) and
                   (p not in selected or high[p]) for p,z in inc.items())
    items=triples+pairs
    def search(i,chosen):
        if i==len(items):
            yield chosen
        else:
            yield from search(i+1,chosen)
            ext=chosen|{items[i]}
            if accept(ext):
                yield from search(i+1,ext)
    leaves=0
    for d in search(0,set()):
        leaves+=1
        yield d
    assert leaves<=potential(t,pieces,set())
    stats["terminal_calls"]+=1

def disjoint(starts,k):
    a=sorted(starts)
    return all(y-x>=k for x,y in zip(a,a[1:]))

def choices(t,pieces,batch,later,stats):
    """Greedily hit every box, using future potential as the cost."""
    k=len(batch[0])
    occ=occurrences(t,pieces,k)
    old=potential(t,pieces,later|set(batch))
    paid=Q(0)
    for selected in subsets(batch):
        boxes=[]
        actions=defaultdict(set)
        for box in product(*[list(combinations(occ[u],2))+
                              list(combinations(occ[u],3)) for u in selected]):
            if not disjoint([i for b in box for i in b],k):
                continue
            tag=len(boxes)
            boxes.append(box)
            menus=[[(i,) for i in b]+([b] if len(b)==2 else []) for b in box]
            for act in product(*menus):
                actions[act].add(tag)
        if not boxes:
            continue
        stats["boxes"]+=len(boxes)
        costs={}
        frac=defaultdict(Q)
        for act,hits in actions.items():
            marks=[(i,k,len(a)==2 and i==a[0]) for a in act for i in a]
            new=isolate(pieces,marks)
            cost=potential(t,new,later)
            x=Q(1)
            for a in act:
                x*=W[k] if len(a)==1 else W[k]**2/V[k]
            for h in hits:
                frac[h]+=x
            paid+=cost*x
            costs[act]=cost,new
        assert all(frac[i]>=1 for i in range(len(boxes)))
        todo=set(range(len(boxes)))
        while todo:
            act=min((a for a in actions if actions[a]&todo),
                    key=lambda a:(costs[a][0]/len(actions[a]&todo),a))
            todo-=actions[act]
            stats["double_reopens"]+=sum(len(a)==2 for a in act)
            yield set(selected),costs[act][1]
    assert paid<=old,(t,paid,old)
    stats["fractional_checks"]+=1

def long_sets(t,limit,stats):
    # Repeated contents only. A representative is unique by content.
    n=len(t)
    def rec(i,chosen,marks):
        free=isolate(((0,n,n),),marks)
        yield chosen,tuple((i,j,limit) for i,j,_ in free)
        for start in range(i,n-limit):
            for end in range(start+limit+1,n+1):
                u=t[start:end]
                if u not in chosen and t.find(u,t.find(u)+1)>=0:
                    stats["long_marks"]+=1
                    yield from rec(end,chosen|{u},marks+[(start,len(u),False)])
    yield from rec(0,set(),[])

def solve(t,limit=L,budget=None,stats=None):
    assert t and 4<=limit<=L
    if stats is None:
        stats=Counter()
    n=len(t)
    B=budget if budget is not None else max(8,isqrt(n.bit_length()))
    assert B>0
    batches=[]
    heavy=[]
    for k in range(min(limit,n-1),3,-1):
        freq=Counter(t[i:i+k] for i in range(n-k+1))
        b=[]
        load=0
        for u,f in sorted(freq.items()):
            if f<2:
                continue
            if f>B:
                heavy.append(u)
                continue
            if load+f>B:
                batches.append(b)
                b,load=[],0
            b.append(u)
            load+=f
        if b:
            batches.append(b)
    stats["heavy_types"]+=len(heavy)
    def descend(depth,pieces,dic):
        if depth==len(batches):
            for short in last_layer(t,pieces,stats):
                for extra in subsets(heavy):
                    yield dic|short|set(extra)
            return
        batch=batches[depth]
        later={u for b in batches[depth+1:] for u in b}
        for items,rest in choices(t,pieces,batch,later,stats):
            yield from descend(depth+1,rest,dic|items)
    best=n+1
    sol=None
    for long,pieces in long_sets(t,limit,stats):
        for d in descend(0,pieces,long):
            stats["evaluations"]+=1
            score,rules=evaluate(t,d)
            if score<best:
                best,sol=score,rules
    assert sol is not None
    built={}
    for key,rhs in sol.items():
        built[key]=''.join(token if len(token)==1 else built[token] for token in rhs)
        assert built[key]==key
    assert built[t]==t
    return best,sol

def patterns(n):
    def more(prefix,m):
        if len(prefix)==n:
            yield prefix
        else:
            for i in range(m+2):
                yield from more(prefix+chr(97+i),max(m,i))
    yield from more('a',0)

def test():
    if not __debug__:
        raise SystemExit("Run without -O.")
    stats=Counter()
    checked=0
    def check(t,**kw):
        nonlocal checked
        ans,_=solve(t,stats=stats,**kw)
        ref=oracle(t)
        assert ans==ref,(t,ans,ref)
        checked+=1
        return ans
    for n in range(1,9):
        for t in patterns(n):
            check(t)
    print(f"Up to renaming, all strings of lengths 1..8: {checked}.")
    for n in range(9,11):
        for u in product('ab',repeat=n):
            check(''.join(u))
    print(f"Plus all binary strings of lengths 9..10: {checked} cumulative.")
    import random
    rng=random.Random(261032298)
    for _ in range(300):
        n=rng.randrange(11,17)
        k=rng.randrange(2,6)
        t=''.join(rng.choice('abcde'[:k]) for i in range(n))
        check(t,limit=5,budget=3)
    structured=['abcabc','aaaaaa','abababababab','abcabcabcabc',
                'abcdzabcd','abcdabcdabcd','abcdexabcdeyabcde',
                'abxyabxykabxy','aaaaabaaaaa','abccabccabcc',
                'xyxyxyqxyxyxy','abcdefgabcdefg','aaaabaaaacaaaa',
                'abcdeXabcdeYabcdeZabcde','abcabcXabcabcYabcabc',
                'abcdefghiXabcdefghi','abaabaabaaba','abbbacabbba']
    for t in structured:
        a=check(t)
        assert check(t,limit=4,budget=2)==a
        print(f"g({t}) = {a}")
    assert all(stats[k]>0 for k in ['loop_candidates','heavy_types','long_marks',
                                   'double_reopens','fractional_checks'])
    print(f"All {checked} comparisons passed.")
    print(dict(sorted(stats.items())))

if __name__=='__main__':
    import sys
    if len(sys.argv)==1:
        test()
    else:
        t=sys.argv[1]
        score,rules=solve(t)
        print("Size",score)
        names={w:("S" if w==t else "A"+str(i)) for i,w in enumerate(rules)}
        for w,rhs in rules.items():
            print(names[w],"->"," ".join(names.get(z,repr(z)) for z in rhs))
