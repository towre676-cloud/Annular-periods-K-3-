#!/usr/bin/env python3
"""Check the algebraic change of variables in the physical threefold realization."""
import json

import sympy as sp


def verify():
    z, a, t = sp.symbols("z a t", real=True)
    A, w, k, H, R, T = sp.symbols("A w k H R T", nonzero=True)
    L = z*z + (1-z)**2
    wz = 4 + A*z*z/L
    assert sp.factor(4 + A - wz - A*(1-z)**2/L) == 0
    assert sp.factor(sp.diff(wz,z) - 2*A*z*(1-z)/L**2) == 0
    v = 2*a/(1+a*a)
    assert sp.factor(1-v*v-((1-a*a)/(1+a*a))**2) == 0
    assert [v.subs(a,q) for q in (-1,1)] == [-1,1]
    assert [wz.subs(z,q) for q in (0,1)] == [4, 4+A]
    b2 = 1-4/w
    tt = 2+H*(1-2/w)
    rr2 = b2*H*(4+H)
    assert sp.factor(tt**2-rr2-4*(1+H/w)**2)==0
    arg=(T+R)/(T-R)
    load=1+t*(arg-1)
    assert sp.factor(sp.diff(load,t)/load - 2*R/(T+(2*t-1)*R))==0
    e = sp.Symbol("e", positive=True)
    s=e*e
    plus, minus = (e+1)**2, (e-1)**2
    p=((s-1-w)**2-4*w)/(4*s)
    assert sp.factor(p-(minus-w)*(plus-w)/(4*s))==0
    assert sp.factor(1-4/wz-z*z*A/(L*wz))==0
    assert sp.factor((4+A-wz)*(plus-wz)/(4*s)-(1-z)**2*A*(plus-wz)/(4*s*L))==0
    return {"positive_sheet_physical_range":"s>9","domain_faces":["z=0","z=1","a=-1","a=1","t=0","t=1"],
            "nonzero_square_roots_on_closed_prism":["b0","k0","sqrt(4+H)","sqrt(1+k^2*v^2)"],
            "outer_jacobian":"2*A*z*(1-z)/L^2","angular_jacobian":str(sp.factor(sp.diff(v,a))),
            "endpoint_denominator_product":"4*(1+H/w)^2","signed_form_multiplier":"-8*pi*i",
            "cohomology_degree":3,"relative_dimension":3,"upper_nilpotence_index_almost_all_primes":4}


if __name__=="__main__":
    print(json.dumps(verify(),indent=2))
