from dataclasses import dataclass
from collections import Counter
ST=Counter();serial=0
def key_new():
 global serial
 serial+=1;return serial
@dataclass(frozen=True)
class Shape:
    uid:int; s:int; d:int; left:object=None; right:object=None
    @property
    def leaf(self):return self.left is None
    @property
    def c(self):return self.right.s
    @property
    def size(self):return 1 if self.leaf else self.left.size+self.right.size
    @property
    def height(self):return 1 if self.leaf else 1+max(self.left.height,self.right.height)
    def boundaries(self):return [self.s] if self.leaf else self.left.boundaries()+self.right.boundaries()

def build(bounds,d):
    if len(bounds)==1:return Shape(key_new(),bounds[0],d)
    k=len(bounds)//2;c=bounds[k]
    return Shape(key_new(),bounds[0],d,build(bounds[:k],c),build(bounds[k:],d))

def split_leaf(T,x):
    assert T.s<x<T.d or (not T.leaf and T.s<=x<T.d)
    if T.leaf:
        assert T.s<x<T.d
        ST['real inserted leaf boundaries']+=1
        return build([T.s,x],T.d)
    if x<T.c:return Shape(T.uid,T.s,T.d,split_leaf(T.left,x),T.right)
    return Shape(T.uid,T.s,T.d,T.left,split_leaf(T.right,x))

def balance(T):
    if T.leaf:return T,False
    if 4*max(T.left.size,T.right.size)>3*T.size:
        ST['real regional rebuilds']+=1;ST['rebuilt leaf volume']+=T.size
        return build(T.boundaries(),T.d),True
    U,done=balance(T.left)
    if done:return Shape(T.uid,T.s,T.d,U,T.right),True
    V,done=balance(T.right)
    return Shape(T.uid,T.s,T.d,T.left,V),done
