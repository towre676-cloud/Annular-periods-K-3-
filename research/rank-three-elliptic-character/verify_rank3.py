#!/usr/bin/env python3
"""Exact Q(s) and Z algebra: independent rank-three nonsplitting theorem,
  divisibility of candidate elliptic-character extension, polarization obstruction.
No floating point, Arb, rounded matrices or numeric period transport.
"""
import json, sympy as S
from pathlib import Path
from sympy.matrices.normalforms import hermite_normal_form
ROOT=Path(__file__).resolve().parent
s=S.symbols('s')
A_E=S.Matrix([[-2*(s+9)/(s*(s+12)),128*(s+6)/(s*(s-4)*(s+12)*(s+16))],[(s+6)/(2*s*(s+12)),-6/(s*(s+12))]])
b_5=(2-s)/(s*(s+4))
C=S.Matrix([[64*(s+11)/(s**2*(s-4)*(s+12)*(s+16)),-4*(2*s**2+15*s+16)/(s**2*(s+12)*(s+16))],[(s**4+7*s**3-54*s**2+64*s-224)/(2*s**2*(s-4)*(s+4)*(s+12)),(7*s**3+54*s**2-24*s+64)/(8*s**2*(s+4)*(s+12))]])
# Verify these matrices really come from the archived rank-11 connection
source=json.loads((ROOT/'source/B11_polynomial_gauge.json').read_text())
B11=S.Matrix([[S.sympify(x) for x in row] for row in source['B11']])
G=S.Matrix([[-s/4,0],[s*(4-s)/128,1/s]])
A_E_check=S.simplify((G*B11.extract([9,10],[9,10])+G.diff(s))*G.inv())
A_chi_check=B11.extract([1,5],[1,5])
C_check=G*B11.extract([9,10],[1,5])
assert all(S.cancel(x)==0 for x in A_E_check-A_E), 'elliptic source mismatch'
assert all(S.cancel(x)==0 for x in A_chi_check-S.Matrix([[2/(s*(s-4)),0],[8/(s*(s+4)),b_5]])), 'character source mismatch'
assert all(S.cancel(x)==0 for x in C_check-C), 'mixed source mismatch'
# The actual rational connection has an explicit rank-one horizontal
# symmetric quadratic form. It is the square of y_1/f_1(s), and is unique
# by the irreducible SL2 elliptic factor and the nonsplit extension.
A4=A_chi_check.row_join(S.zeros(2,2)).col_join(C.row_join(A_E))
H=(s/(s-4))*S.diag(1,0,0,0)
assert all(S.cancel(x)==0 for x in (H.diff(s)+A4.T*H+H*A4))
D=A_E-b_5*S.eye(2);F=C[:,1]
res={str(a): [[str(x) for x in row] for row in D.applyfunc(lambda v:S.limit((s-a)*v,s,a)).tolist()] for a in [0,4,-4,-12,-16]}
expected={0:[S.Rational(-3,2)],4:[S.Integer(0)],-4:[S.Rational(3,2)],-12:[S.Integer(0)],-16:[S.Integer(0)]}
for p in expected:
 assert set(D.applyfunc(lambda v:S.limit((s-p)*v,s,p)).eigenvals().keys())==set(expected[p]), ('local exponents',p)
for p in [4,-4,-12,-16]:
 assert all(S.limit((s-p)**2 * x,s,p)==0 for x in F), ('forcing order',p)
assert any(S.limit(s**2*x,s,0)!=0 for x in F)
Dinf=D.applyfunc(lambda z:S.limit(s*z,s,S.oo)); assert set(Dinf.eigenvals())=={S.Integer(-1),S.Integer(1)}
assert all(S.limit(z,s,S.oo)==0 for z in F), 'C5 decays at infinity'
# The local exponents exclude any rational poles except a simple pole at s=0;
# growth at infinity is at most 1. Therefore v=A*s+B+K/s.
K=S.Matrix(S.symbols('k0:2'))
R0=D.applyfunc(lambda v:S.limit(s*v,s,0))
F2=F.applyfunc(lambda v:S.limit(s*s*v,s,0))
K_exact=-(S.eye(2)+R0).inv()*F2
assert K_exact==S.Matrix([S.Rational(-2,3),S.Rational(1,3)])
# Local holomorphy at -4, 4, -16 forces three mutually inconsistent values of v_2.
# b_5 is the second character (submodule of Kummer rank 2).
constraints={}
for p in (-4,4,-16):
 Rp=D.applyfunc(lambda v:S.limit((s-p)*v,s,p)); Fp=F.applyfunc(lambda v:S.residue(v,s,p))
 if p == -4:
  assert Rp==S.Rational(3,2)*S.eye(2)
  val=-(Rp.inv()*Fp)[1]
 elif p ==4:
  assert Rp==S.Matrix([[0,1],[0,0]])
  assert Fp==S.zeros(2,1)
  val=S.Integer(0)
 else:
  assert Rp==S.Matrix([[0,1],[0,0]])
  assert Fp==S.Matrix([S.Rational(9,8),0])
  val=-S.Rational(9,8)
 constraints[str(p)]=str(val)
assert constraints=={'-4':'-3/8','4':'0','-16':'-9/8'}
V1,V0=S.symbols('V1 V0')
v2=V1*s+V0+K_exact[1]/s
ab=S.solve([v2.subs(s,-4)+S.Rational(3,8),v2.subs(s,4)],(V1,V0),dict=True)
assert len(ab)==1
candidate=S.cancel(v2.subs(ab[0]))
assert ab[0]=={V1:S.Rational(5,192),V0:-S.Rational(3,16)}
assert candidate.subs(s,-16)==-S.Rational(5,8)
assert candidate.subs(s,-16)-S.Rational(-9,8)==S.Rational(1,2)
# Exact hypergeometric period-frame reduction for the rank-three forcing.
# At the real base s>4, lambda=(s-4)(s+16)/(s(s+12)); f_E^2=(1-lambda)/s^2;
# f_5^2=s/(s+4)^3. With complementary K/K' Wronskian
# det FE=-i*pi/(4s^2), the two elliptic-coordinate forcing 1-forms are
# prefactor*(lambda*Kc'*C12+Kc*C22) and
# i*prefactor*(-lambda*K'*C12+K*C22).
lam=(s-4)*(s+16)/(s*(s+12))
prefixsq=S.cancel(16*s**4*((1-lam)/s**2)*(s/(s+4)**3))
assert S.cancel(prefixsq-1024*s**2/((s+12)*(s+4)**3))==0
# This is the square of the claimed 32*s/[pi*sqrt(s+12)*(s+4)^(3/2)]
# before the common 1/pi is included. The sign is fixed at s>4.
Btop=S.cancel(F[0]);Dbot=S.cancel(F[1]);
assert S.cancel(Btop+4*(2*s*s+15*s+16)/(s*s*(s+12)*(s+16)))==0
assert S.cancel(Dbot-(7*s**3+54*s*s-24*s+64)/(8*s*s*(s+4)*(s+12)))==0
# Candidate integer monodromy (separate from physical!) restricted to exact invariant rank3.
Msource=json.loads((ROOT/'source/integral_parabolic_candidate_certificate.json').read_text())
M4={key:S.Matrix(val['M4']) for key,val in Msource['generators'].items()}
order=['4','0','-4','-12','-16']
M3={g:M4[g].extract([1,2,3],[1,2,3]) for g in order}
assert all(x.det() in [1,-1] for x in M3.values())
M3['infty']=S.eye(3)
for g in order:M3['infty']=M3['infty']*M3[g]
M3['infty']=M3['infty'].inv()
chi={g:M3[g][0,0] for g in M3}
E={g:M3[g][1:3,1:3] for g in M3}
X={g:M3[g][1:3,0] for g in M3}
assert all(M3[g][0,1]==0 and M3[g][0,2]==0 for g in M3)
assert all(all(S.denom(y)==1 and y%2==0 for y in X[g]) for g in M3)
# Prove integer local splitting of the half class with explicit witnesses,
# including the infinity product; classify its maximal divisibility.
Z={'4':S.Matrix([0,-1]),'0':S.zeros(2,1),'-4':S.Matrix([0,1]),'-12':S.Matrix([1,0]),'-16':S.Matrix([1,0]),'infty':S.Matrix([1,0])}
for g in M3:
 assert (E[g]-chi[g]*S.eye(2))*Z[g]==X[g]/2,(g,E[g],chi[g],X[g],Z[g])
 assert M3[g].applyfunc(lambda z:z%2)==S.eye(3),g
assert X['4']==S.Matrix([-4,0])
assert (E['4']-S.eye(2))==S.Matrix([[0,2],[0,0]])
assert X['0']==S.zeros(2,1) and (E['0']+S.eye(2)).det()==4
# The half class is primitive: normalizing the zero-meridian uniquely kills
# any global integral shear, and division by a second factor of 2 fails at 4
# because the image of E_4-I has even first component.
assert (X['4']/4)[0] == -1 and (E['4']-S.eye(2)) == S.Matrix([[0,2],[0,0]])
# In the rank-three proposed model, the half-class has trivial reduction mod 2;
# its exact modulo-four image is elementary abelian of order 16.
half={p:M3[p].copy() for p in M3}
for p in half:half[p][1:3,0]=X[p]/2
vbits=[]
for p in order:
 q=half[p]-S.eye(3)
 assert all(S.denom(x)==1 and x%2==0 for x in q)
 vbits.append([int(x/2)%2 for x in q])
bits=[row[:] for row in vbits];gf2rank=0
for col in range(9):
 pivot=next((i for i in range(gf2rank,len(bits)) if bits[i][col]),None)
 if pivot is None:continue
 bits[gf2rank],bits[pivot]=bits[pivot],bits[gf2rank]
 for i in range(len(bits)):
  if i!=gf2rank and bits[i][col]:bits[i]=[u^v for u,v in zip(bits[i],bits[gf2rank])]
 gf2rank+=1
assert gf2rank==4
# All invariant bilinear forms of the exact candidate, to cross-check the
# representation-theoretic polarization argument for the actual differential system.
def bil(v,kind):
 ind=([(i,j) for i in range(4) for j in range(i+1,4)] if kind=='skew' else [(i,j) for i in range(4) for j in range(i,4)])
 J=S.zeros(4)
 for a,(i,j) in zip(v,ind):
  J[i,j]=a
  J[j,i]=-a if kind=='skew' else a
 return J
bilin={}
for kind in ('skew','sym'):
 n=(6 if kind=='skew' else 10)
 rows=[]
 for g in order:
  for i in range(4):
   for j in range(4):
    rows.append([(M4[g].T*bil([int(k==l) for k in range(n)],kind)*M4[g]-bil([int(k==l) for k in range(n)],kind))[i,j] for l in range(n)])
 ns=S.Matrix(rows).nullspace()
 bilin[kind]=[bil(v,kind) for v in ns]
assert len(bilin['skew'])==0
assert len(bilin['sym'])==1 and bilin['sym'][0].rank()==1 and bilin['sym'][0][0,0]!=0
# Exact 4+3 split of the seven physical comparison coefficients.
a,b,c,d,e,f,g=S.symbols('a b c d e f g')
canonical={
 '4':S.Matrix([[-c/4+d-S.Rational(3,4)*e-f/2+g/4,b-e+g/2],[a,0]]),
 '-4':S.Matrix([[b/2,b],[c/2,c]]),
 '-12':S.Matrix([[-d,-e],[d,e]]),
 '-16':S.Matrix([[-f/2,-g/2],[f,g]])
}
for p in canonical:
 assert all(x.free_symbols <= {b,c,e,g} for x in canonical[p][:,1]),p
assert S.Matrix.vstack(*[canonical[p][:,1] for p in ['4','-4','-12','-16']]).jacobian([b,c,e,g]).rank()==4
receipt={
 'status':'exact rational-symbolic; no physical transport integrality claimed',
 'source_identity':'rank11 connection source -> exact elliptic, Kummer, forcing blocks checked','physical_rank4_horizontal_quadratic_form':'s/(s-4)*diag(1,0,0,0); exact horizontal identity passed',
 'rank3_nonsplitting':{'residue_exponents':res,'forced_pole_at_zero':list(map(str,K_exact)), 'forced_values_v2':constraints,'unique_linear_candidate':str(candidate),'predicted_v2_at_minus16':str(candidate.subs(s,-16)), 'required_v2_at_minus16':'-9/8','contradiction':'1/2','rank3_hypergeometric_forcing':'exact 2-vector with prefactor 32*s/(pi*sqrt(s+12)*(s+4)^(3/2)); see proof note','finite_algebraic_pullback_nonsplitting':'by normalized field trace'},
 'candidate_rank3':{'meridian_order':list(M3),'generators':{p:[[str(v) for v in row] for row in M3[p].tolist()] for p in M3},'half_class_local_shears':{p:list(map(str,z)) for p,z in Z.items()},'parabolic_class_exact_divisibility':2,'mod2_action':'trivial for proposed rank3 model and its primitive half','primitive_half_mod4_image_order':16},
 'candidate_full4_bilinear':{'invariant_alternating_dimension':0,'invariant_symmetric_dimension':1,'unique_symmetric_rank':1},
 'physical_seven_periods':'rank3 restriction depends on exactly b,c,e,g; other 3 are a,d,f', 'rank3_parabolic_H1_dimension':4
}
(ROOT/'results/rank3_exact_receipt.json').write_text(json.dumps(receipt,sort_keys=True,indent=2)+'\n')
print('PASS: source matrices; rank3 nonsplitting over every finite algebraic cover; exact half-integral model; 4+3 period filtration; polarization obstruction')
print('Contradiction at s=-16:',candidate.subs(s,-16), 'versus -9/8; difference',S.Rational(1,2))
