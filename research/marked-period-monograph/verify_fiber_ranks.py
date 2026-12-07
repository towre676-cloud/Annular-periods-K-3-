#!/usr/bin/env python3
"""Check the outgoing Cartier constants and the ramified smooth Legendre fiber."""
import argparse
import hashlib
import json
from math import comb
from pathlib import Path

import sympy as sp
from flint import nmod_poly

from verify_eta_transport import original_forcings
from verify_gluing import transformed_source
from verify_rank_eleven_pcurvature import reduce_poly, source_coefficients, taylor_obstruction

HERE = Path(__file__).resolve().parent
S = sp.Symbol("s")


def rational_abel_section(path):
    _,e,c,_ = transformed_source(path)
    s,x,v=S,sp.Symbol("X"),sp.Symbol("v")
    base=s*(s+12)
    derivative=lambda expression:sp.factor(sp.diff(expression,s)/base.diff(s))
    poly=v*(v-64)
    f=x*(x-v)*(x-v+64)
    telescope=x**2*(v**2-64*v+4096-x**2)/2
    fs=f.diff(v)
    expected=poly*(3*fs**2-2*f*fs.diff(v))/4-poly.diff(v)*f*fs/2+f**2/4
    assert sp.expand(f*telescope.diff(x)-sp.Rational(3,2)*f.diff(x)*telescope-expected)==0
    xg=(s+12)*(s+16);yg=16*xg
    point={v:base,x:xg}
    assert sp.cancel(f.subs(point)-yg**2)==0
    pg=poly.subs(v,base)
    xprime=derivative(xg)
    boundary=(telescope.subs(point)-pg*xprime*fs.subs(point)
              -pg*xprime**2*f.diff(x).subs(point)/2+derivative(pg*xprime)*yg**2)/(2*yg**3)
    value=-sp.Rational(15,2)/(s+6)**3
    assert sp.cancel(boundary-value)==0
    a,b = c[2,6],c[3,6]
    force=sp.factor((a.diff(s)+e[2,3]*b-(e[2,3].diff(s)/e[2,3]+e[3,3])*a)
                    *s*pg/base.diff(s)**2)
    gauge=sp.Rational(305,96)-77*s/320-27*s**2/320-sp.Rational(110,3)/(s+12)
    assert sp.cancel(force-derivative(pg*derivative(gauge))-gauge/4-value)==0
    return {"section":str((xg,yg)), "normalized_LS":str(value), "rational_summand":str(gauge)}


def run(path):
    _, forcings = original_forcings(path)
    factors = [sp.cancel(2*(S+6)*f) for f in forcings]
    parts = [sp.apart(f,S) for f in factors]
    for factor in factors:
        for point, logarithmic_derivative in [(-6,sp.Rational(1,12)),(-12,-sp.Rational(1,192))]:
            regular = sp.cancel((S-point)**2*factor)
            assert sp.simplify((regular.diff(S)+regular*logarithmic_derivative).subs(S,point))==0
    raw,_,_ = source_coefficients(path)
    ids = [5,9,10]
    marker=[[raw[i][j] for j in ids] for i in ids]
    curves = []
    for p in [11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,313]:
        q=(p-1)//2
        s=nmod_poly([0,1],p)
        modulus=s*(s+12)
        hasse=sum((comb(q,j)**2*modulus**(q-j)*(modulus-64)**j
                   for j in range(q+1)), 0*s)
        g=s**q*hasse
        def taylor_value(a):
            return int(g.derivative()(a))
        assert (taylor_value(-6)*12-int(g(-6)))%p==0
        assert (taylor_value(-12)*192+int(g(-12)))%p==0
        constants=[]
        for factor in factors:
            num,den=[reduce_poly(sp.Poly(f,S,domain=sp.QQ),p) for f in sp.fraction(factor)]
            polynomial,_=divmod(g*num,den)
            assert polynomial.degree()<2*p-1
            constants.append(int(polynomial[p-1]))
        assert any(constants)
        if p%3==1:
            assert (3*constants[0]-8*constants[1])%p==0
        else:
            assert constants[1]==0
        local=[[(reduce_poly(a,p),reduce_poly(b,p)) for a,b in row] for row in marker]
        values=taylor_obstruction(local,p,(-6)%p)
        assert values.rank()==1 and (values**2).rank()==0
        assert all(values[i,j]==0 for i in (1,2) for j in (1,2))
        curves.append({"prime":p,"outgoing_Cartier_constants":constants,
                       "marked_elliptic_rank_at_minus_six":1,"absolute_elliptic_rank_at_minus_six":0})
    return {"source_SHA256":hashlib.sha256(path.read_bytes()).hexdigest(),
            "unit_character_Abel":rational_abel_section(path),
            "partial_fractions":list(map(str,parts)), "finite_checks":curves}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source",type=Path,nargs="?",default=HERE.parent/
                        "rank-three-elliptic-character/source/B11_polynomial_gauge.json")
    parser.add_argument("--output",type=Path)
    args=parser.parse_args()
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    result=json.dumps(run(args.source),indent=2)+"\n"
    if args.output:
        args.output.write_text(result)
    else:
        print(result,end="")
