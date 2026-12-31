import sympy as s
H=s.Matrix([[1,1],[1,-1]])
A=H*s.diag(3,1)*H.inv()
B=H*s.diag(4,2)*H.inv()
assert A*s.diag(2,-3)*B==s.Matrix([[9,-5],[0,-16]])
L=s.diag(s.Rational(1,9),s.Rational(-1,16))
D=s.diag(s.Rational(-9,5),1)
assert D*L*A*s.diag(2,-3)*B*D.inv()==s.Matrix([[1,1],[0,1]])
t=s.symbols('t')
for d,target in [(2,1-t),(3,t*(1-t))]:
    N=1<<d
    def asc(S,T):
        return sum((S>>i&1) and not(T>>i&1) and (T>>j&1) for i in range(d) for j in range(i))
    L=s.Matrix(N,N,lambda S,T:t**asc(S,T) if T&S==T else 0)
    F=s.Matrix(N,N,lambda i,j:int(i^j==N-1))
    assert s.expand((L.inv()*F*L)[2,1]-target)==0
print("PASS: exact unit-shear factorization and the 2-, 3-bit q-deformed complement obstruction; no circuit timing")
