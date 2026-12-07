#!/usr/bin/env python3
"""Check simultaneous low-degree torsion for the two Mordell--Weil generators."""
import argparse
import json
from pathlib import Path

from flint import fmpz_poly
from verify_torsion_specializations import run


def division_normalized(x, a, b, limit):
    y2 = x*(x-a)*(x-b)
    b2, b4, b8 = -4*(a+b), 2*a*b, -(a*b)**2
    unit = x**0
    f = {1:unit,2:unit,3:3*x**4+b2*x**3+3*b4*x*x+b8,
         4:2*x**6+b2*x**5+5*b4*x**4+10*b8*x*x+b2*b8*x+b4*b8}
    for n in range(5,limit+1):
        k = n//2
        if n%2:
            left, right = f[k+2]*f[k]**3, f[k-1]*f[k+1]**3
            if k%2:
                right *= 16*y2*y2
            else:
                left *= 16*y2*y2
            f[n] = left-right
        else:
            f[n] = f[k]*(f[k+2]*f[k-1]**2-f[k-2]*f[k+1]**2)
    return f


def joint():
    s = fmpz_poly([0,1])
    a = s*(s+12)
    b = a-64
    x = (s+12)*(s+16)
    y = 16*x
    t = s+6
    assert y*y == x*(x-a)*(x-b)
    slope = s+22
    assert 2*y*slope == 3*x*x-2*(a+b)*x+a*b
    assert slope*slope+a+b-2*x == t*t
    assert slope*(x-t*t)-y == 60*t
    f = division_normalized(x,a,b,18)
    f_q = division_normalized(t*t,a,b,4)
    assert f_q[3] == -256*(t-15)*(t+15)*(4*t-15)*(4*t+15)
    assert f_q[4] == -4096*(2*t-15)*(2*t+15)*(4*t*t+225)*(17*t*t-450)
    results = []
    for row in run(18):
        for coefficients in row.get('factors_degree_at_most_four_low_to_high',[]):
            h = fmpz_poly([int(c) for c in coefficients])
            assert y.gcd(h).degree()==0
            g_order = next((n for n in range(3,19) if f[n].gcd(h).degree()==h.degree()),None)
            results.append({'P_order':row['order'],'s_minpoly_low_to_high':coefficients,
                            'G_order':g_order if g_order is not None else 'infinite'})
    assert [r for r in results if r['G_order']!='infinite']==[
        {'P_order':4,'s_minpoly_low_to_high':['6','1'],'G_order':4}]
    return {'doubling_G':'((s+6)^2,60*(s+6))','simultaneous_low_degree':results}


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path)
    args=parser.parse_args()
    if not __debug__:
        raise RuntimeError('Run with Python assertions enabled')
    body=json.dumps(joint(),indent=2)+'\n'
    if args.output:
        args.output.write_text(body,encoding='utf-8')
    print(body,end='')
