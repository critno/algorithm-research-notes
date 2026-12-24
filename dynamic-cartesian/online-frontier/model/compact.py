"""Direct addressed cache. Each line has at most one outgoing edge per point.
No alphabet sized dictionary, bit packing or hashing.
"""
class Compact:
    def __init__(self,n,T):
        self.n,self.T = n,T
        self.buf = [None]*(4*n*(T+1))

    def address(self,k):
        (u,v),t,side,reverse,alpha = k
        state = (alpha or t)-int(reverse)
        assert 0<=u<v<self.n and 0<=state<=self.T
        return 4*(u*(self.T+1)+state)+2*side+int(reverse)

    def __getitem__(self,k):
        cell = self.buf[self.address(k)]
        if cell is None or cell[0]!=k: raise KeyError((k,cell))
        return cell[1]

    def __setitem__(self,k,value):
        self.buf[self.address(k)] = (k,value)

    def update(self,mapping):
        for k,v in mapping.items(): self[k] = v
