#!/usr/bin/env python3
"""Exact finite-characteristic sample p-curvature of physical rank4 and rank3.
Finite-prime arithmetic diagnostic only; not a proof of global nilpotence for all primes.
"""
from pathlib import Path
import json,sympy as S, math
s=S.symbols('s')
AE=S.Matrix([[-2*(s+9)/(s*(s+12)),128*(s+6)/(s*(s-4)*(s+12)*(s+16))],[(s+6)/(2*s*(s+12)),-6/(s*(s+12))]])
Achi=S.Matrix([[2/(s*(s-4)),0],[8/(s*(s+4)),(2-s)/(s*(s+4))]])
C=S.Matrix([[64*(s+11)/(s**2*(s-4)*(s+12)*(s+16)),-4*(2*s**2+15*s+16)/(s**2*(s+12)*(s+16))],[(s**4+7*s**3-54*s**2+64*s-224)/(2*s**2*(s-4)*(s+4)*(s+12)),(7*s**3+54*s**2-24*s+64)/(8*s**2*(s+4)*(s+12))]])
A4=Achi.row_join(S.zeros(2)).col_join(C.row_join(AE))
A3=A4.extract([1,2,3],[1,2,3])

def series_rat(q,p,x0):
    num,den=S.fraction(S.cancel(q));n=S.Poly(num,s);d=S.Poly(den,s)
    def jets(poly):
        arr=[0]*p
        for (k,),c in poly.terms():
            if S.denom(c)%p==0:raise ValueError('bad denom prime')
            c=int(S.numer(c))*pow(int(S.denom(c)),-1,p)%p
            for j in range(min(k,p-1)+1): arr[j]=(arr[j]+c*math.comb(k,j)*pow(x0,k-j,p))%p
        return arr
    n=jets(n);d=jets(d)
    if d[0]%p==0:raise ValueError('point at pole')
    a=[0]*p; di=pow(d[0],-1,p)
    for j in range(p):
        t=n[j]
        for k in range(1,j+1):t-=d[k]*a[j-k]
        a[j]=(t*di)%p
    return a

def pcurv(A,p,x0):
    n=A.rows
    coeff=[[[0 for _ in range(n)]for _ in range(n)]for _ in range(p)]
    for i in range(n):
        for j in range(n):
            z=series_rat(A[i,j],p,x0)
            for k in range(p):coeff[k][i][j]=z[k]
    now=[ [row[:] for row in block]for block in coeff ]
    for j in range(1,p):
        nxt=[[[0]*n for _ in range(n)]for _ in range(p)]
        for k in range(p):
            if k+1 < p:
                for i in range(n):
                    for a in range(n):nxt[k][i][a]=((k+1)*now[k+1][i][a])%p
            for r in range(k+1):
                L=now[r];R=coeff[k-r]
                for i in range(n):
                    for a in range(n):
                        v=sum(L[i][b]*R[b][a] for b in range(n))
                        nxt[k][i][a]=(nxt[k][i][a]+v)%p
        now=nxt
    return S.Matrix(now[0])

def nilindex(M,p):
    X=S.eye(M.rows)
    for k in range(1,M.rows+1):
        X=X*M
        if all(x%p==0 for x in X):return k
    return None

if __name__=='__main__':
    rows=[]
    for p in [5,7,11,13,17]:
        poles={v%p for v in [0,4,-4,-12,-16]}
        choices=[x for x in range(1,p) if x not in poles]
        for x0 in choices[:2]:
            for tag,A in [('rank3',A3),('rank4',A4)]:
                M=pcurv(A,p,x0)
                ni=nilindex(M,p)
                rows.append({'p':p,'s':x0,'system':tag,'nilpotence_index':ni})
                print(p,x0,tag,'index',ni,flush=True)
    (Path(__file__).parent/'results').mkdir(exist_ok=True)
    (Path(__file__).parent/'results/finite_pcurvature.json').write_text(json.dumps(rows,indent=2)+'\n')
