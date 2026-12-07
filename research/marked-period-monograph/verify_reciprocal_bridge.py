#!/usr/bin/env python3
"""Verify the characteristic-zero bridge and marked sections, and its all-p formula at selected primes.

Pass the research/ directory containing rank-three-elliptic-character/ and the
preceding monograph. If installed beside that monograph's previous scripts, omit it.
Requires SymPy and python-flint.
"""
import argparse
import hashlib
import json
from math import comb
from pathlib import Path
import sys

import sympy as sp
from flint import nmod_poly

s,x=sp.symbols("s x")
P=s*(s-1)*(s-9)
M=s*(s+1)*(s+9)
c=2880


def scalar(r,sgn,lam=0):
    poly=P if sgn==1 else M
    flux=poly*(r.diff(s)-lam*r)
    return sp.cancel(flux.diff(s)-lam*flux+(s-3*sgn)*r)


def symbolic_checks(path, transformed_source):
    n,e,mix,_=transformed_source(path)
    a,b=(s-1)*(s-9),(s+1)*(s+9)
    j=sp.Matrix([
        [6*a*(71*s**2+302*s-153)/b,
         12*a*(71*s**3+122*s**2-899*s-54)/(s*b)],
        [-6*s*(71*s**3-567*s**2-791*s+6087)/b,
         -12*a*(71*s**2-37*s-686)/b]
    ])
    plus,minus=n[:2,:2],n[2:4,2:4]
    bridge=(n[2:4,:2]-j.diff(s)-j*plus+minus*j).applyfunc(sp.factor)
    assert (bridge-sp.Matrix([[0,0],[c*s/b,c*(s**2+9)/(s*b)]])).applyfunc(sp.cancel)==sp.zeros(2)

    def row_coefficient(row,lam):
        return sp.factor(row[0]-(s*row[1]).diff(s)+lam*s*row[1])
    lam=-1/(2*s)
    reflected_eta=[row_coefficient(n[i,2:4],lam) for i in (4,5)]
    direct_eta=[row_coefficient(n[i,:2]+n[i,2:4]*j,lam) for i in (4,5)]
    assert reflected_eta[0]==-1/(20*s) and direct_eta[0]==0
    rm=-(11*s+13)/(30*s*(s+1))
    rp=-48*(3*s**2-31*s-20)/(s*(s+1))
    assert sp.cancel(reflected_eta[1]-scalar(rm,-1,lam)-4/(15*s)-6/(5*s**2))==0
    correction=c*(s*rm-((s**2+9)*rm).diff(s)+lam*(s**2+9)*rm)
    assert sp.cancel(direct_eta[1]+correction-scalar(rp,1,lam)+6912/s**2)==0
    one=row_coefficient(n[6,:2],0)
    assert sp.cancel(one-scalar(-262/(5*(s+1))-71*s/5+sp.Rational(708,5),1)+144)==0

    c1_log=2/(s*(s-4))
    mu=row_coefficient(mix[0,:2],c1_log)
    mu2=sp.factor((s-4)**2/s*row_coefficient(mix[1,2:4],(2-s)/(s*(s+4))).subs(s,-s))
    g=-3*(s+1)/(s*(s-4))
    assert sp.cancel(mu-scalar(12/s,1,c1_log)-12*g)==0
    assert sp.cancel(mu2-scalar(-2/(15*s)+8/(15*s**2),1,c1_log)+g/30)==0
    f=x*(x*x+(s**2-6*s-3)*x+16*s)
    numerator=-2*x*x*(x-4)*(s*s+s*x-2*s-3*x+9)
    fs,fx=f.diff(s),f.diff(x)
    expected=P*(3*fs**2-2*f*fs.diff(s))/4-P.diff(s)*f*fs/2+(s-3)*f**2
    assert sp.expand(f*numerator.diff(x)-sp.Rational(3,2)*fx*numerator-expected)==0
    endpoint=-4*s*(s-4)/3
    f_at=sp.factor(f.subs(x,endpoint))
    assert sp.factor(f_at+3*(4*s*(s-1)/9)**2*s*(s-4))==0
    moving=(numerator-P*endpoint.diff(s)*fs-P*endpoint.diff(s)**2*fx/2
            +(P*endpoint.diff(s)).diff(s)*f)
    assert sp.factor(moving.subs(x,endpoint)/(2*f_at*(4*s*(s-1)/9)*s)-g)==0
    return plus,minus,bridge


def verify_denominators(path, transformed_source, source_frame):
    """Certify effective characteristic and ordinary-locus exclusions of the seven-state shears."""
    n,t,mix,_ = transformed_source(path)
    raw = sp.Matrix(json.loads(path.read_text())["B11"])
    triangular = n.row_join(sp.zeros(7,4)).col_join(mix.row_join(t))
    direct = source_frame()
    a,b=(s-1)*(s-9),(s+1)*(s+9)
    assert sp.factor(direct.det(method="domain-ge")) == -2000*s**5/(a**2*b) or sp.cancel(
        direct.det(method="domain-ge")+2000*s**5/(a**2*b)) == 0
    singular=(0,1,-1,4,-4,9,-9,-12,-16)
    cusp_product=sp.Poly(sp.prod(s-x for x in singular),s,domain=sp.QQ)
    def support(entries):
        primes=set()
        for expression in entries:
            d=sp.Poly(sp.denom(sp.cancel(expression)),s,domain=sp.QQ)
            lead=d.LC()
            primes.update(sp.factorint(abs(int(lead.p))))
            primes.update(sp.factorint(int(lead.q)))
            rem=d.monic()
            while rem.degree()>0:
                part=rem.gcd(cusp_product)
                assert part.degree()>0, rem
                rem=rem.exquo(part)
        return sorted(primes)
    source_primes=support(direct)
    raw_primes=support(raw)
    triangle_primes=support(triangular)
    assert set(source_primes)|set(raw_primes) == {2,3,5,467}
    assert set(triangle_primes) == {2,3,5}
    return {"source_frame_constant_primes":source_primes,"original_matrix_constant_primes":raw_primes,
            "triangular_matrix_constant_primes":triangle_primes,
            "all_finite_denominator_roots_in":singular,
            "source_frame_determinant":"-2000*s^5/((s-1)^2*(s-9)^2*(s+1)*(s+9))"}


def polynomials(matrix,source_coeffs):
    den=sp.lcm([sp.denom(sp.cancel(x)) for x in matrix])
    cleared=matrix.applyfunc(lambda x:sp.cancel(den*x))
    as_poly=lambda x:sp.Poly(x,s,domain=sp.QQ)
    return as_poly(den),[[as_poly(x) for x in row] for row in cleared.tolist()]


def modular_checks(bridge_blocks,p,curv):
    plus,minus,bridge=bridge_blocks
    matrix=plus.row_join(sp.zeros(2)).col_join(bridge.row_join(minus))
    den,nums=polynomials(matrix,curv.source_coefficients)
    d=curv.reduce_poly(den,p)
    n=curv.iterated_connection(d,[[curv.reduce_poly(x,p) for x in row] for row in nums],p)
    sq=curv.mul(n,n)
    cube=curv.mul(sq,n)
    assert all(not x for row in cube for x in row)
    t=nmod_poly([0,1],p)
    h=curv.hasse_solution(p);k=h(-t)
    pp=t*(t-1)*(t-9);pm=t*(t+1)*(t+9)
    v=[k,t*k.derivative()]
    w=[-pp*h.derivative(),(t-1)*(t-9)*h]
    for i in range(2):
        for j in range(2):
            left=sq[2+i][j]*(pp*pm)**p
            right=(d**2*c*(t**2+9))**p*v[i]*w[j]
            assert left==right
    coeff=0;lift=[0]
    for i in range(1,p):
        coeff=(c*pow(i,-1,p)-coeff)%p
        lift.append(coeff*int(h[i])%p)
    z=nmod_poly(lift,p)
    assert (pm*z.derivative()).derivative()+(t+3)*z==c*(t*h+(t**2+9)*h.derivative())
    q=(p-1)//2;eps=pow(-3,q,p)
    def eta(y,source):
        return [(-int(y[q])*pow(20,-1,p))%p,
                (4*int(y[q])*pow(15,-1,p)+6*int(y[q+1])*pow(5,-1,p)-6912*int(source[q+1]))%p]
    beta=eta(k,t**0); lifted=eta(z,h)
    assert any(beta) and (beta[0]*lifted[1]-beta[1]*lifted[0])%p==0
    if eps==1:
        assert (8*beta[0]+3*beta[1])%p==0
    else:
        assert eps==p-1 and beta[0]==0
    return {"p":p,"epsilon":1 if eps==1 else -1,"eta_hasse_inputs":[beta,lifted],
            "squared_bridge_polynomial_identity":True,"horizontal_lift":True}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("research",type=Path,nargs="?",default=Path(__file__).resolve().parent.parent)
    args=parser.parse_args();research=args.research.resolve()
    sys.path.insert(0,str(research/"marked-period-monograph"))
    from verify_gluing import transformed_source
    from verify_rank_seven import source_frame
    import verify_rank_eleven_pcurvature as curv
    path=research/"rank-three-elliptic-character/source/B11_polynomial_gauge.json"
    blocks=symbolic_checks(path,transformed_source)
    primes=[11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101]
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    report={"source_SHA256":hashlib.sha256(path.read_bytes()).hexdigest(),
            "symbolic_checks":["rational_bridge_gauge","two_eta_rows","trivial_row",
                               "two_sunrise_Abel_rows","cubic_telescoper","algebraic_endpoint"],
            "effective_denominators":verify_denominators(path,transformed_source,source_frame),
            "finite_checks":[modular_checks(blocks,p,curv) for p in primes]}
    print(json.dumps(report,indent=2))


if __name__=="__main__":
    main()
