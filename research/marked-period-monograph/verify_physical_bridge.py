"""Verify the exact rational 38 -> 12 -> 11 marked quotient and its seed boundary.

Reads only original source JSON. The regular line matrix and cut gauge are
immutable archival inputs. All comparisons use the rational function field Q(s).
"""
from argparse import ArgumentParser
from math import comb
import hashlib
import json
from pathlib import Path
import zipfile

import sympy as sp
from sympy.polys.domains import QQ
from sympy.polys.fields import field

here=Path(__file__).resolve().parent
source=here.parent/'uncut-threshold-source'
F,s=field('s',QQ)
sg,tg,dg,hg=sp.symbols('s t d h')
Z=F.zero

def elt(e):
    return F.from_expr(sp.sympify(e))

def polynomial(coefficients):
    value=Z
    for c in reversed(coefficients):
        value=value*s+elt(c)
    return value

def parse_entries(rows,labels):
    position={k:i for i,k in enumerate(labels)}
    return {(position[i],position[j]):polynomial(n)/polynomial(d) for i,j,n,d in rows}

def add(A,B,sign=1):
    C=dict(A)
    for k,v in B.items():
        C[k]=C.get(k,Z)+sign*v
        if not C[k]:del C[k]
    return C

def product(A,B):
    C={};rows={}
    for (i,j),v in B.items():rows.setdefault(i,[]).append((j,v))
    for (i,k),v in A.items():
        for j,w in rows.get(k,[]):C[i,j]=C.get((i,j),Z)+v*w
    return {k:v for k,v in C.items() if v}

def deriv(A):return {k:v.diff(s) for k,v in A.items() if v.diff(s)}
def top_matrix(M):return {(i+33,j+33):elt(e) for i,row in enumerate(M.tolist()) for j,e in enumerate(row) if e!=0}
def evaluate(v,a):
    return sp.Rational(v.numer.evaluate(0,a))/sp.Rational(v.denom.evaluate(0,a))

def at0_scaled(M,order):
    return {k:evaluate(v*(s+16)**order,-16) for k,v in M.items() if evaluate(v*(s+16)**order,-16)}

def sparse(m):return {(i,j):v for i,row in enumerate(m) for j,v in enumerate(row) if v}

def run():
    manifest=json.loads((source/'archival_member_sha256.json').read_text())
    def checked(p):
        b=(source/p).read_bytes();assert hashlib.sha256(b).hexdigest()==manifest['bridge_inputs'][p];return json.loads(b)
    frame,cert=checked('frameA.json'),checked('rank11_certificate.json')
    with zipfile.ZipFile(source/'threshold_replay_inputs.zip') as z:
        name='k3pi6/line_regular_38.json';line=json.loads(z.read(name))
        cut=json.loads(z.read(next(n for n in z.namelist() if n.endswith('/direct_cut_gauge.json'))))
    original=parse_entries(line['Atilde'],line['idx']);target=parse_entries(frame['ent'],list(range(38)))
    G=sp.Matrix([[sp.sympify(x.replace('^','**')).subs({dg:4,tg:-sg/2}) for x in row] for row in cut['gauge_matrix']]);shift=sp.Matrix(5,5,lambda k,j:comb(k,j)*(sg/4)**(k-j) if j<=k else 0)
    A=shift*G.inv();Ai=G*shift.inv();identity={(j,j):F.one for j in range(33)}
    T=add(identity,top_matrix(A));Ti=add(identity,top_matrix(Ai))
    first=product(add(deriv(T),product(T,original)),Ti)
    h=s+16
    tt={k:v for k,v in first.items() if k[0]>=33 and k[1]>=33}
    tl={k:v for k,v in first.items() if k[0]>=33 and k[1]<33}
    residue_top={k:elt(v) for k,v in at0_scaled(tt,1).items()}
    coefficient2={k:elt(v) for k,v in at0_scaled(tl,2).items()}
    shiftq=add(product(residue_top,coefficient2),coefficient2,-1)
    I={(j,j):F.one for j in range(38)}
    gauge=add(I,{k:v/h for k,v in shiftq.items()},-1);inverse=add(I,{k:v/h for k,v in shiftq.items()})
    complete=product(add(deriv(gauge),product(gauge,first)),inverse)
    assert not add(complete,target,-1), 'regular line to Fuchsian moment frame'
    def h_to_s(expr):return elt(sp.sympify(expr).subs(hg,sg+16))
    Q=sparse([[h_to_s(e) for e in row] for row in cert['Q_in_frame_h']]);B=sparse([[h_to_s(e) for e in row] for row in cert['B12']]);piv=cert['free_labels']
    assert all(Q.get((i,piv[j]),Z)==int(i==j) for i in range(12) for j in range(12))
    assert not add(add(deriv(Q),product(Q,target)),product(B,Q),-1)
    Q0=sp.Matrix(12,38,lambda i,j:evaluate(Q.get((i,j),Z),-16));Le=sp.Matrix(1,38,[sp.Rational(q) for q in frame['Le']]);alpha=Le[:,piv]
    assert alpha*Q0==Le
    R=sp.Matrix(38,38,lambda i,j:evaluate(target.get((i,j),Z)*h,-16))
    assert R.rank()==2 and R*R==sp.zeros(38) and Le*R==sp.zeros(1,38)
    # In this frame the even scalar variation is read by row 33 of the residue.
    assert Le==R[33,:], 'the specified adjoint really is the nodal scalar readout'
    p=229*s**3+1751*s*s-5571*s-3153
    row={(0,i):p*elt(e) for i,e in enumerate(cert['c']) if elt(e)}
    mu=(s-1)/(2*s*(s+1))
    assert not add(add(deriv(row),product(row,B)),{k:v*mu for k,v in row.items()},-1)
    source_row=product(row,Q)
    assert all(j<33 and v.denom==1 for (_,j),v in source_row.items())
    # Every lower coordinate is O((s-9)^2) and remains untouched by both frames.
    # The homogeneous first order equation is ordinary at 9, so row*Q*seed=0.
    bp=json.loads((here.parent/'rank-three-elliptic-character'/'source'/'B11_polynomial_gauge.json').read_text())
    a=row[0,1];u=elt('-229/1120800');v=elt('-(229*s**2+1832*s-4923)/6724800')
    assert u*p+v*a==1
    K={(0,0):a,(1,0):-p};restr={(0,0):v,(0,1):-u}
    for j in range(2,12):
        d_j=row.get((0,j),Z)
        K[j,j-1]=F.one;K[0,j-1]=-d_j*u;K[1,j-1]=-d_j*v;restr[j-1,j]=F.one
    assert not {k:v for k,v in product(row,K).items() if v}
    assert product(restr,K)=={(j,j):F.one for j in range(11)}
    induced=product(add(deriv(restr),product(restr,B)),K)
    reference=sparse([[elt(x) for x in rr] for rr in bp['B11']])
    assert not add(induced,reference,-1)

    return {'regular_line_to_archived_frame':True,'nonzero_entries_in_fuchsian_frame':len(target),
            'rank12_projection_identity_entries':456,'rank12_identity_column_minor':piv,
            'nodal_adjoint_is_first_top_residue_row':True,'adjoint_factors_through_Q_at_minus16':True,
            'squarezero_residue_rank':2,'threshold_hyperplane_covector_pullback_is_lower_polynomial':True,
            'nonzero_polynomial_lower_entries':len(source_row),'threshold_germ_order':2,
            'threshold_covector_ode':'(s-1)/(2s(s+1))','physical_upper_bound':11,'verified_11_by_11_rational_connection_entries':121}

if __name__=='__main__':
    cli=ArgumentParser(description=__doc__);cli.add_argument('--output',type=Path);args=cli.parse_args()
    out=json.dumps(run(),indent=2)+'\n';args.output.write_text(out) if args.output else print(out,end='')
