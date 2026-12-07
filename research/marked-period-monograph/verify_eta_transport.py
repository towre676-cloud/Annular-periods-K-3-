#!/usr/bin/env python3
"""Exact integral comparison for the two adjacent repeated-character pencils.

Requires SymPy and the preceding monograph's verify_gluing.py and
verify_rank_seven.py (in the same directory or on PYTHONPATH).
"""
import argparse
from functools import lru_cache
import hashlib
import json
from pathlib import Path

import sympy as sp
from verify_gluing import s, transformed_source

HERE = Path(__file__).resolve().parent
T = sp.Symbol('t')


class Laurent:
    """An exact lazy Laurent expansion of a rational function in the local uniformizer."""
    def __init__(self, expr):
        numerator, denominator = map(lambda f: sp.Poly(f,T), sp.fraction(sp.cancel(expr)))
        self.zero = numerator.is_zero
        if self.zero:
            return
        vnum = min(e[0] for e in numerator.monoms())
        vden = min(e[0] for e in denominator.monoms())
        self.order = vnum-vden
        self.num = [numerator.nth(vnum+j) for j in range(numerator.degree()-vnum+1)]
        self.den = [denominator.nth(vden+j) for j in range(denominator.degree()-vden+1)]

    @lru_cache(maxsize=None)
    def at(self, power):
        if self.zero or power<self.order:
            return sp.Integer(0)
        n = power-self.order
        value = self.num[n] if n<len(self.num) else 0
        value -= sum(self.den[j]*self.at(power-j) for j in range(1,min(n+1,len(self.den))))
        return value/self.den[0]


def local_pairing(operator, forms, multiplier, place):
    """Compute all res(v_i * multiplier * f_j ds), independently of free local solutions."""
    x = 1/T if place=='infinity' else T+place
    a,b,c = [z.subs(s,x) for z in operator]
    if place=='infinity':
        a,b = a*T**4,2*T**3*a-T**2*b
    operators = [Laurent(z) for z in (c,b,a)]
    sources = [Laurent(f.subs(s,x)) for f in forms]
    partners = [Laurent((multiplier*f).subs(s,x)*sp.diff(x,T)) for f in forms]
    shift = min(v.order-j for j,v in enumerate(operators) if not v.zero)
    k = sp.Symbol('k')
    indicial = sp.factor(sum(z.at(shift+j)*sp.ff(k,j) for j,z in enumerate(operators)))
    resonances = [int(root) for root in sp.solve(indicial,k) if root.is_Integer]
    rows = []
    for source in sources:
        low = min([source.order-shift]+resonances)
        high = max([low]+[-1-p.order for p in partners]+resonances)
        coeffs = sp.symbols('v:'+str(high-low+1))
        equations = []
        for n in range(low,high+1):
            value = sum(coeffs[u-low]*sum(z.at(n+shift-u+j)*sp.ff(u,j) for j,z in enumerate(operators))
                        for u in range(low,n+1))
            equations.append(value-source.at(n+shift))
        solutions = sp.linsolve(equations,coeffs)
        assert solutions
        solution = next(iter(solutions))
        residues = [sp.simplify(sum(p.at(-1-u)*solution[u-low] for u in range(low,high+1)))
                    for p in partners]
        assert all(value.is_Rational for value in residues)
        rows.append(residues)
    return str(indicial),sp.Matrix(rows)


def cup_certificate(op, forms, multiplier, places):
    total = sp.zeros(len(forms))
    records = []
    for place in places:
        indicial,matrix = local_pairing(op,forms,multiplier,place)
        total += matrix
        records.append({'place':str(place),'indicial':indicial,'residues':serialize(matrix)})
    assert total==total.T
    return total,records


def serialize(matrix):
    return [[str(v) for v in row] for row in matrix.tolist()]


def original_forcings(path):
    n,e,c,_ = transformed_source(path)
    p = s*(s+1)*(s+9)
    beta = -1/(2*s)
    kappa = sp.factor((2*(s+6))**2/(s*(s+12)*(s-4)*(s+16)))
    out,up = [],[]
    for j in (4,5):
        first,second = c[2,j],c[3,j]
        b,d = e[2,3],e[3,3]
        out.append(sp.factor((sp.diff(first,s)+beta*first+b*second-(sp.diff(b,s)/b+d)*first)*s/kappa))
        row_a,row_b = n[j,2],sp.factor(n[j,3]/((s+1)*(s+9)))
        up.append(sp.factor(-row_a+sp.diff(p*row_b,s)-beta*p*row_b))
    return up,out


def geometric_comparison():
    x,y,A,B=sp.symbols('x y A B')
    u=-y*(x+16)/(x*(y-4))
    v=-y/x
    c=2*y*(x+4*y)/(x**3*(y-4)**2)
    f_e=x*y*(x*y+64)*(x+y+12)
    f_m=-B*(A+1)*(A+B)*(A*A-4*B)
    assert sp.factor(f_m.subs({A:u,B:v},simultaneous=True)-c*c*f_e)==0
    ix=-4*(A+4*B)/(B*(A+1))
    iy=4*(A+4*B)/(A+1)
    assert sp.factor(ix.subs({A:u,B:v},simultaneous=True)-x)==0
    assert sp.factor(iy.subs({A:u,B:v},simultaneous=True)-y)==0
    jac=sp.factor(sp.Matrix([u,v]).jacobian([x,y]).det())
    assert sp.factor(jac/c)==-2
    # Reflected sunrise cubic: s=-t, sigma=(A+1-t)/A, zeta antisymmetric.
    t=(A+1)*(A+B)/B
    sigma=sp.factor((A+1-t)/A)
    original_jac=sp.Matrix([-t,sigma]).jacobian([A,B]).det()
    assert sp.factor(B*A*original_jac/((t-1)*sigma))==1
    zeta_square=(t-1)**2*(A*A-4*B)*sigma**2/(4*A**2)
    assert sp.factor(zeta_square-sigma*(sigma**2+((t-3)**2-12)*sigma/4+t))==0
    # Outgoing cubic: s=x and original X=x(x+y+12), Y^2=x W^2.
    X=x*(x+y+12)
    base=x*(x+12)
    assert sp.factor(X*(X-base)*(X-base+64)-x*f_e)==0
    # All quantities use omega=dx/(2y). Pairing with x*omega is fixed across cubics.
    fm=x*(x*x+((s+3)**2-12)*x/4-s)
    fe=x*(x-s)*(x-s+64)
    def verify_reduction(f,flux,a,b,H):
        diff=-flux*sp.diff(f,s)/2-(a+b*x)*f-2*f*sp.diff(H,x)+H*sp.diff(f,x)
        assert sp.factor(diff)==0
    verify_reduction(fe,s*(s-64),0,-sp.Rational(1,2),(32-s)*x+x*x/2)
    verify_reduction(fm,s*(s+1)*(s+9),-s*(s+7),-6,(s*s+4*s-9)*x/2+6*x*x)
    return {'A':str(u),'B':str(v),'C_over_W':str(c),'jacobian':str(jac),
            'holomorphic_pullback_multiplier':'-4','fiber_pairing_ratio':'12'}


def run(path):
    up,out=original_forcings(path)
    S=s*(s+12)
    r=sp.diff(S,s)
    P=S*(S-64)
    beta=-1/(2*s)
    a=P/r**2
    b=sp.diff(P,s)/r**2-P*sp.diff(r,s)/r**3
    outgoing_operator=(a,sp.factor(b+2*beta*a),sp.factor(sp.Rational(1,4)+a*(beta**2+sp.diff(beta,s))+b*beta))
    g=-(s*s+42*s-144)/(8*(s+6)**3)
    # Holomorphic outgoing two-form corresponds to scalar f=1/S'.
    e_matrix,e_local=cup_certificate(outgoing_operator,out+[g,1/r],r/s,[0,4,-6,-12,-16,'infinity'])
    E=sp.Matrix([[-sp.Rational(1,6),-sp.Rational(1,32)],[-sp.Rational(1,32),0]])
    assert e_matrix[:2,:2]==E and e_matrix[:2,2]==sp.zeros(2,1)
    assert e_matrix[2,2]==sp.Rational(3,4)
    assert e_matrix.nullspace()==[sp.Matrix([0,16,0,1])]
    p=s*(s+1)*(s+9)
    incoming_operator=(p,sp.diff(p,s)-2*beta*p,(beta**2-sp.diff(beta,s))*p-beta*sp.diff(p,s)+s+3)
    M,m_local=cup_certificate(incoming_operator,up,s,[0,-1,-9,'infinity'])
    assert up[0]==1/(20*s)
    assert M==sp.Matrix([[0,-sp.Rational(2,75)],[-sp.Rational(2,75),sp.Rational(32,225)]])
    assert M*E==sp.eye(2)/1200
    geom=geometric_comparison()
    hol_multiplier=sp.Rational(-4,20)*(-16)
    other_multiplier=sp.factor(12*M[0,1]/(E[0,1]*hol_multiplier))
    assert hol_multiplier==other_multiplier==sp.Rational(16,5)
    return {'source_SHA256':hashlib.sha256(path.read_bytes()).hexdigest(),
            'incoming_scalar_forcings':list(map(str,up)), 'outgoing_scalar_forcings':list(map(str,out)),
            'outgoing_gram_including_section_and_holomorphic_form':serialize(e_matrix),
            'outgoing_local_residues':e_local,'incoming_gram':serialize(M),'incoming_local_residues':m_local,
            'geometric_map':geom,'two_comparison_multipliers':[str(hol_multiplier),str(other_multiplier)],
            'middle_lattice_elementary_divisors':[2,6],'minimal_product_of_two_integral_indices':3}


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source',type=Path,nargs='?',default=HERE.parent/'rank-three-elliptic-character/source/B11_polynomial_gauge.json')
    parser.add_argument('--output',type=Path)
    args=parser.parse_args()
    if not __debug__:
        raise RuntimeError('Run with Python assertions enabled')
    body=json.dumps(run(args.source),indent=2)+'\n'
    if args.output:
        args.output.write_text(body,encoding='utf-8')
    print(body,end='')
