"""Why identical input/output wires do not prove uninterrupted co-travel."""
def records(a):
    out=[]
    for i in a:
        if not out or i>out[-1]: out.append(i)
    return out

def cell(L,R,low,high):
    def first(A):
        return next((k for k,x in enumerate(A) if x in high),len(A))
    def filt(A,values):
        return [x for x in A if x in values]
    def wire(values):
        r = max(filt(R,values),default=0)
        return [x for x in records(filt(L,values)) if x<r]
    a = max(filt(L[:first(L)],low),default=0)
    b = max(filt(R[:first(R)],low),default=0)
    ed = wire(low)
    parts = [[x for x in ed if x<=min(a,b)],
             [x for x in ed if b<x<=a],
             [x for x in ed if x>a]]
    return ed, [x for x in parts if x], wire(low|high)

if __name__ == '__main__':
    D,A,B = {1,2,3,4},{5},{6}
    L,R = [1,3],[6,2,5,4] # ordered outward from the seam
    q = cell(L,R,D,A)
    r = cell(L,R,D|A,B)
    s = cell(L,R,D,A|B)
    assert q[0]==s[0]==[1,3] and q[-1]==r[0] and r[-1]==s[-1]==[1,3]
    assert q[1]==[[1],[3]] and r[1]==s[1]==[[1,3]]
    print('same input/output:',q[0],r[-1])
    print('((D,A),B) internal ED pieces:',q[1],r[1])
    print('(D,(A,B)) internal ED pieces:',s[1])
    print('PASS counterexample to throughness inferred from interface alone')
