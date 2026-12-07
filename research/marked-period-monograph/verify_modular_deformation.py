#!/usr/bin/env python3
"""Verify the rational de Rham telescoper, modular coordinate, and CM enumeration.

Requires SymPy and python-flint. Run with Python assertions enabled. All computed
identities and class-polynomial decisions use exact arithmetic.
"""
from fractions import Fraction
from itertools import combinations_with_replacement
import json
from math import isqrt

from flint import fmpz_poly
import sympy as sp


def differential_identity():
    k, t, u = sp.symbols("k t u")
    r = t*(t-k) + (1-k)*u
    coefficients = [3*k-1, 27*k**2-14*k-5, 6*(k-1)*(4*k**2+k-1),
                    4*k*(k-1)**2*(k+1)]
    a = (-2*(3*k-1)*t**3 + (7*k+1)*t**2
         + 2*(k-1)*(3*k-7)*t*u + k*(3*k-7)*t
         - 3*(k-1)**2*u**2 - 2*(k-1)*(3*k-7)*u)
    b = ((3*k**2-18*k+23)*t**2 - 6*(k-1)**2*t*u
         + 2*k*(3*k-7)*t - (k-1)*(3*k-7)*u)
    def derivative_numerator(v, polynomial):
        return ((v*(v+1)*sp.diff(polynomial,v)+(v+sp.Rational(1,2))*polynomial)*r
                - sp.Rational(5,2)*v*(v+1)*polynomial*sp.diff(r,v))
    target = sum(coefficient * sp.rf(sp.Rational(1,2), i) * (t+u)**i * r**(3-i)
                 for i, coefficient in enumerate(coefficients))
    assert sp.expand(2*target-derivative_numerator(t,a)-derivative_numerator(u,b)) == 0

    # Conjugation through g=sqrt(2/(1+k))*f(x), x=((k-1)/(k+1))^2.
    x = ((k-1)/(k+1))**2
    def theta(g):
        return (k*k-1)/4 * (sp.diff(g,k) + g/(2*(1+k)))
    g = sp.Function("g")(k)
    shifted = g
    for numerator in (1,2,3):
        shifted = theta(shifted) + sp.Rational(numerator,4)*shifted
    pulled = (theta(theta(theta(g)))-x*shifted).expand()
    pulled = [sp.factor(pulled.coeff(sp.diff(g,k,i))) for i in range(4)]
    common_ratio = sp.factor(pulled[0]/coefficients[0])
    assert all(sp.cancel(y-common_ratio*z)==0 for y,z in zip(pulled,coefficients))
    return [str(v) for v in coefficients]


def modular_identities():
    k, r, h = sp.symbols("k r h")
    H = 128*(k**2+6*k+1)/(k-1)**2
    h_r = 64*(r+1)**2/(r-1)**2
    j = (h+256)**3/h**2
    jp = (h+16)**3/h
    assert sp.cancel(h_r+4096/h_r-H.subs(k,r**2)) == 0
    assert sp.cancel(256/(H+128)-((k-1)/(k+1))**2)==0
    hh = h+4096/h
    assert sp.cancel(j+jp-(hh**2+49*hh-6656))==0
    assert sp.cancel(j*jp-(hh+272)**3)==0
    a = (r-1)**2/(8*(r**2+1))
    j_curve = 256*(1-3*a)**3/(a**2*(1-4*a))
    assert sp.cancel(j_curve-jp.subs(h,h_r))==0
    assert sp.cancel(1-4*a-4*a.subs(r,-r))==0
    physical_H = H.subs(k,-3)
    trace = physical_H**2+49*physical_H-6656
    norm = (physical_H+272)**3
    assert (trace,norm)==(-5696,8998912)
    assert trace**2-4*norm==-3*(2*544)**2
    return int(physical_H), [1,int(-trace),int(norm)]


def rational_cm_parameters():
    # Fundamental orders from the class-number one/two theorem and their
    # nonmaximal orders from the ring class number formula.
    degree_one = [-3,-4,-7,-8,-11,-12,-16,-19,-27,-28,-43,-67,-163]
    degree_two = [-15,-20,-24,-32,-35,-36,-40,-48,-51,-52,-60,-64,-72,
                  -75,-88,-91,-99,-100,-112,-115,-123,-147,-148,-187,
                  -232,-235,-267,-403,-427]
    def polynomial(d):
        p=fmpz_poly.hilbert_class_poly(d)
        assert p.degree() in (1,2) and p[p.degree()]==1
        return p
    rational = {d:-int(polynomial(d)[0]) for d in degree_one}
    candidates = []
    for a,b in combinations_with_replacement(degree_one,2):
        candidates.append(((a,b),rational[a]+rational[b],rational[a]*rational[b]))
    for d in degree_two:
        p=polynomial(d)
        candidates.append(((d,d),-int(p[1]),int(p[0])))
    result = {}
    for discriminants,trace,norm in candidates:
        root,perfect = sp.integer_nthroot(abs(norm),3)
        H = int(root if norm>=0 else -root)-272
        if not perfect or H**2+49*H-6656 != trace:
            continue
        discriminant=(2*H+768)**2-4*(H-128)**2
        if discriminant<0 or isqrt(discriminant)**2!=discriminant:
            continue
        if H==128:
            roots=["0","infinity"]
        else:
            roots=sorted({Fraction(2*H+768+sign*isqrt(discriminant),2*(H-128))
                          for sign in [-1,1]})
            roots=[str(root) for root in roots]
        assert discriminants[0]==discriminants[1]
        result[str(discriminants[0])]={"H":H,"parameters":roots}
    assert set(result)=={"-4","-7","-8","-24","-40","-72","-88","-232"}
    return result


def cm_period_lattices():
    gram = sp.diag(2,4,-4)
    result = {}
    for d in (-4,-7,-8,-24,-40,-72,-88,-232):
        if d in (-4,-7):
            multiplier = 1 if d == -4 else 2
            v = sp.Matrix([1,0,multiplier])
            basis = sp.Matrix([[0,2*multiplier],[1,0],[0,1]])
            expected = sp.diag(4,8*multiplier**2-4)
        else:
            n = -d//4
            b,c = (n-2)//4,(n+2)//4
            v = sp.Matrix([0,b,c])
            basis = sp.Matrix([[1,0],[0,c],[0,b]])
            expected = sp.diag(2,2*n)
        assert v.T*gram*basis==sp.zeros(1,2) and basis.T*gram*basis==expected
        minors=[basis.extract(rows,[0,1]).det() for rows in ((0,1),(0,2),(1,2))]
        assert abs(sp.gcd_list(minors))==1
        result[str(d)]=[int(expected[0,0]),int(expected[1,1])]
    return result


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    coefficients=differential_identity()
    H,poly=modular_identities()
    print(json.dumps({"de_Rham_operator_ascending":coefficients,"physical_H":H,
                      "physical_j_minimal_polynomial":poly,
                      "rational_CM_periods":rational_cm_parameters(),
                      "CM_binary_lattice_diagonals":cm_period_lattices()},indent=2))
