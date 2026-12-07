"""Verify the algebraic contour reduction and the interval deciding the half-integer.

Usage: python verify_signed_contour.py [source] [--output receipt.json]
The three archived ball inputs and the rational regular gauge are immutable. This
replays their product and independently evaluates the elliptic comparison period.
The original Taylor transport supplies the input balls' analytic error bounds.
"""
import argparse
from fractions import Fraction
from hashlib import sha256
import json
from math import comb
from pathlib import Path
import re
import zipfile

import sympy as sp
from flint import acb, acb_mat, arb, ctx, fmpq

INPUTS = {
    'k3pi6/phi_circle.txt':'9ce71e30830bc87de67571c1f07479d9ac91e739313f7e4125195dac74bdd503',
    'k3pi6/V_path.txt':'9b3d65a3aea3ae603b62b3aecb0834c2f24f13836f885769fd3ba003831a6d69',
    'k3pi6/line_regular_38.json':'6531d8859495caf0319b341b5b4dce8d4f75dcca157d1398d7928ed6b4d24b43',
    'k3pi6/active_sup.json':'1c9109f6a809b03d5c1a0cb29c5208cbd79caea42b2fb452aadeddc9892d3924',
}


def outer_marks():
    s,w,y=sp.symbols('s w y')
    p=((s-1-w)**2-4*w)/(4*s)
    H=p-y*y
    T=2+H*(1-2/w)
    R2=(1-4/w)*H*(H+4)
    assert sp.cancel(T*T-R2-4*(1+H/w)**2)==0
    assert sp.cancel(4*s*(p+1)-(w-s-1)**2)==0
    assert sp.cancel(4*s*(p+w)-(s+w-1)**2)==0
    factors=[w,w-4,w-1,4*s*p,4*s*(p+4),w-s-1,4*s*(p+5),w+s-1,4*s*(p+w+1)]
    factors=[sp.factor(f) for f in factors]
    at_node=[sp.factor(f.subs(s,-16)) for f in factors]
    for f in at_node:
        assert sp.degree(sp.gcd(f,sp.diff(f,w)),w)==0
    collisions=[]
    for i,f in enumerate(at_node):
        for j,g in enumerate(at_node[:i]):
            shared=sp.gcd(f,g)
            if sp.degree(shared,w)>0:
                collisions.append([j,i,str(shared)])
    assert collisions==[[2,6,'w - 1']]
    assert sp.factor(factors[6].subs(w,1))==s*(s+16)
    assert sp.diff(factors[6],w).subs({s:-16,w:1})==32
    assert all(sp.Poly(f,w).LC().subs(s,-16)!=0 for f in factors)
    xi=sp.Symbol('xi')
    alpha,beta,gamma=s*(s-4)/16,s*(s+12)/16,-s/4
    gy=(1+y*y)*H*(H+4)
    compare=sp.cancel(gy.subs(w,1).subs(y*y,4*xi*xi/s)-64*(xi*xi-alpha)*(xi*xi-beta)*(xi*xi-gamma)/s**3)
    assert compare==0
    assert sp.factor(gy.subs({s:-16,w:1}))==(y*y+1)**2*(y*y+5)
    return {'marked_outer_factors':[str(f) for f in factors],'specialized':[str(f) for f in at_node],
            'collisions':collisions,'moving_root_transverse_w_derivative':32,
            'radial_specialization':str(sp.factor(factors[6].subs(w,1))),
            'node_angular_curve':'(1+y^2)^2*(5+y^2)','outer_residue_to_cut_squared_factor':'s^2/16'}


def real_ball(source):
    source=source.strip()
    match=re.fullmatch(r'\[\+/- ([^]]+)\]',source)
    if match:
        return arb(0,match.group(1))
    match=re.fullmatch(r'\[([^ ]+) \+/- ([^]]+)\]',source)
    if match:
        return arb(match.group(1),match.group(2))
    return arb(source)


def read_ball(source):
    a,b=source.split('|')
    return acb(real_ball(a),real_ball(b))


def rational(x):
    r=Fraction(x)
    return arb(fmpq(r.numerator,r.denominator))


def evaluate(coefficients,z):
    value=acb(0)
    for x in reversed(coefficients):
        value=value*z+rational(x)
    return value


def normalized_vanishing_period(s,degree=50):
    """Laurent coefficient of the branch circle at the midpoint of beta,gamma."""
    alpha=s*(s-4)/16
    beta=s*(s+12)/16
    gamma=-s/4
    c=(beta+gamma)/2
    w=(beta-gamma)/2
    aa,bb=w/c,w/(c-alpha)
    upper=rational('1/5')
    assert aa.abs_upper()<upper and bb.abs_upper()<upper
    # (1+z)^(-1/2): coefficients (-1)^k binom(2k,k)/4^k.
    weights=[rational(Fraction((-1)**k*comb(2*k,k),4**k)) for k in range(2*degree+1)]
    pa=[acb(1)];pb=[acb(1)]
    for n in range(2*degree):
        pa.append(pa[-1]*aa);pb.append(pb[-1]*bb)
    series=acb(0)
    for m in range(degree+1):
        moment=rational(Fraction(comb(2*m,m),4**m))
        series+=moment*sum((weights[k]*weights[2*m-k]*pa[k]*pb[2*m-k] for k in range(2*m+1)),acb(0))
    r=upper**2
    tail=r**(degree+1)*((2*degree+3)/(1-r)+2*r/(1-r)**2)
    series+=acb(arb(0,tail),arb(0,tail))
    return acb(0,arb.pi())*series/(c.sqrt()*(c-alpha).sqrt()),str(tail)


def decide(raw):
    ctx.prec=320
    s=acb(-16,rational('3/2'))
    support=json.loads(raw['k3pi6/active_sup.json'])
    gauge=json.loads(raw['k3pi6/line_regular_38.json'])
    n=len(support)
    assert gauge['idx']==support and n==38
    idx={a:i for i,a in enumerate(support)}
    seed=acb_mat(n,1,[read_ball(x) for x in raw['k3pi6/V_path.txt'].decode().splitlines()])
    monodromy=acb_mat(n,n,[read_ball(x) for x in raw['k3pi6/phi_circle.txt'].decode().splitlines()])
    variation=monodromy*seed-seed
    w=variation[idx[60],0]
    for row,col,num,den in gauge['Pi']:
        if row==60:
            w-=evaluate(num,s)/evaluate(den,s)*variation[idx[col],0]
    period,series_tail=normalized_vanishing_period(s)
    kappa=acb(0,-2*arb.pi()**2/(arb(3)**7*arb(3).sqrt()))
    cube=acb(0,2*arb.pi())**3
    result=kappa*s*w/(cube*period)
    assert (result+2).abs_upper()<arb('1e-20')
    assert w.abs_lower()>2283
    return {'ordinary_scalar_variation':str(w),'elliptic_half_period':str(period),
            'euler_series_absolute_tail_before_prefactor':series_tail,'ratio':str(result),
            'distance_to_minus_two_upper':str((result+2).abs_upper()),'certified_half_integer':-2,
            'threshold_scalar_coefficient':'-17496*sqrt(3)*pi','transport_input_status':'archived outward Taylor enclosures'}


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('archive', nargs='?', default=Path(__file__).resolve().parent.parent/'uncut-threshold-source'/'threshold_replay_inputs.zip',type=Path)
    cli.add_argument('--output',type=Path)
    args=cli.parse_args()
    with zipfile.ZipFile(args.archive) as archive:
        blobs={name:archive.read(name) for name in INPUTS}
    assert all(sha256(blob).hexdigest()==INPUTS[name] for name,blob in blobs.items())
    result={'immutable_members':INPUTS,'exact_reduction':outer_marks(),'interval':decide(blobs)}
    out=json.dumps(result,indent=2)+'\n'
    if args.output:
        args.output.write_text(out)
    else:
        print(out,end='')


if __name__=='__main__':
    main()
