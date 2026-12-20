"""SP10. Run with Python 3.10+ in the same folder as meridians.json."""
from pathlib import Path
from json import loads
import hashlib
src=Path(__file__).with_name('meridians.json').read_bytes()
print("Inputs SHA256",hashlib.sha256(src).hexdigest())
M={int(k):a for k,a in loads(src).items()}
def mul(x,y):return [[sum(a*b for a,b in zip(u,v)) for v in zip(*y)] for u in x]
def row(x,y):return mul([x],y)[0]
def identity(n):return [[int(i==j) for j in range(n)] for i in range(n)]
def rank(A,p):
    A=[[x%p for x in a] for a in A]
    r=0
    for j in range(len(A[0])):
        k=next((k for k in range(r,len(A)) if A[k][j]),None)
        if k is None:continue
        A[r],A[k]=A[k],A[r]
        A[r]=[v*pow(A[r][j],-1,p)%p for v in A[r]]
        for i in range(r+1,len(A)):
            if A[i][j]:A[i]=[(x-A[i][j]*y)%p for x,y in zip(A[i],A[r])]
        r+=1
    return r
u=[0,1,0,0,0,0,1,2,0,0,0]
v=[-91,0,-42,-102,-6,-120,-5,156,-36,-48,-144]
pi=[u,v]
R={0:[[373,-3],[46128,-371]],1:[[247,-2],[30258,-245]],9:[[1,0],[6,1]]}
a=[1,1,1,1,-1,2,1,1,1,1,1]
b=[-76,-103,-35,-85,-6,-100,-107,-76,-30,-40,-120]
N=[[x-int(i==j) for j,x in enumerate(m)] for i,m in enumerate(M[0])]
assert [x+3*y for x,y in zip(row(a,N),b)]==u
assert row(b,N)==[0]*11
assert mul(R[0],[[1],[124]])==[[1],[124]]
assert mul(R[0],[[0],[1]])==[[-3],[1-3*124]]
assert mul(pi,[[int(i==1),int(i==6)-int(i==1)-int(i==4)] for i in range(11)])==identity(2)
print("Integral one-meridian identity verified. No equivariant section over any nonzero unital commutative ring.")
A=[]
for s,m in M.items():
    r=R.get(s,identity(2))
    assert mul(pi,m)==mul(r,pi)
    for i in range(11):
        for j in range(2):
            A.append([int(j==l)*m[i][k]-int(k==i)*r[l][j] for k in range(11) for l in range(2)]+[0])
for i in range(2):
    for j in range(2):
        A.append([pi[i][k]*int(l==j) for k in range(11) for l in range(2)]+[int(i==j)])
assert len(A)==202
for p,r in ((2,19),(3,21),(5,22)):
    got=(rank([z[:-1] for z in A],p),rank(A,p))
    assert got==(r,r+1)
    print("p =",p,"coefficient and augmented ranks",got)
