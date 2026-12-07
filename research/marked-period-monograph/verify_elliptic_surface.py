#!/usr/bin/env python3
"""Reproduce the elliptic-surface, Picard-rank and divisibility calculations.

Requires Python 3 and SymPy. Finite fields and point counts use only integers.
Run from any directory. Optional --output writes a reproducible JSON receipt.
"""
import argparse
import json
from fractions import Fraction
from math import isqrt
from pathlib import Path

import sympy as sp


class FiniteField:
    """F_p or F_p[h]/(h²-n), encoded by the integer a+p*b for a+b*h."""

    def __init__(self, p, degree):
        self.p = p
        self.size = p**degree
        self.n = next(n for n in range(2, p) if pow(n, (p - 1) // 2, p) == p - 1)
        self.elements = range(self.size)
        self.squares = {self.mul(x, x) for x in self.elements}

    def c(self, n):
        return n % self.p

    def add(self, x, y):
        p = self.p
        return ((x % p + y % p) % p) + p * ((x // p + y // p) % p)

    def sub(self, x, y):
        p = self.p
        return ((x % p - y % p) % p) + p * ((x // p - y // p) % p)

    def mul(self, x, y):
        p = self.p
        a, b = x % p, x // p
        c, d = y % p, y // p
        return (a*c + self.n*b*d) % p + p * ((a*d + b*c) % p)

    def chi(self, x):
        return 0 if x == 0 else 1 if x in self.squares else -1

    def cubic(self, a, b):
        return self.size + 1 + sum(
            self.chi(self.mul(x, self.mul(self.sub(x, a), self.sub(x, b))))
            for x in self.elements
        )


def count_by_s(field):
    """Count the minimal surface by summing resolved fibers over s with weights."""
    f = field
    q = f.size
    correction = {f.c(0): 3*q, f.c(4): q, f.c(-12): q, f.c(-16): q}
    total = 0
    for s in f.elements:
        multiplicity = 1 + f.chi(f.mul(f.c(-3), f.mul(s, f.add(s, f.c(4)))))
        if multiplicity:
            a = f.mul(s, f.add(s, f.c(12)))
            total += multiplicity * (f.cubic(a, f.sub(a, f.c(64))) + correction.get(s, 0))
    return total + (1 + f.chi(f.c(-3))) * 4*q


def count_by_v(field):
    """Independent rational parameter, minimal quartic coefficients, explicit y counting."""
    f = field
    q = f.size
    roots = [0]*q
    for y in f.elements:
        roots[f.mul(y, y)] += 1
    total = 4*q  # v=infinity, split I4
    for v in f.elements:
        h = f.mul(v, v)
        a = f.mul(f.c(-144), f.add(h, f.c(2)))
        b = f.mul(f.c(-16), f.mul(f.add(f.mul(f.c(4), h), f.c(9)), f.add(h, f.c(6))))
        total += 1 + sum(
            roots[f.mul(x, f.mul(f.sub(x, a), f.sub(x, b)))] for x in f.elements
        )
        # I2 (possible nonsplit tangents) has one rational exceptional component.
        # I4 here always has all three exceptional components rational.
        if not a or not b:
            total += q
        if a == b:
            total += 3*q
    return total


def squarefree_part(n):
    return int(sp.prod(k for k, v in sp.factorint(n).items() if v % 2))


def picard_certificate():
    records = []
    for p, expected in [(7, (152, 3384)), (11, (240, 17016))]:
        point_counts, known_traces, remaining_traces = [], [], []
        for degree in (1, 2):
            field = FiniteField(p, degree)
            q = field.size
            points = count_by_s(field)
            assert points == count_by_v(field) == expected[degree - 1]
            trace = 4 + 3 + 3 * (1 + field.chi(field.c(-3)))
            trace += sum(1 + field.chi(field.c(a)) for a in (-2, -6, -1))
            point_counts.append(points)
            known_traces.append(trace)
            remaining_traces.append(points - 1 - q*q - q*trace)
        t1, t2 = remaining_traces
        t_abs = isqrt(t2 + p*p)
        assert t_abs*t_abs == t2 + p*p
        solutions = [(e, t) for e in (-1, 1) for t in {t_abs, -t_abs} if e*p+t == t1]
        assert len(solutions) == 1
        epsilon, t = solutions[0]
        assert t % p and abs(t) < 2*p
        records.append({
            "prime": p, "point_counts": point_counts, "known_normalized_traces": known_traces,
            "residual_traces": remaining_traces, "residual_linear_eigenvalue": epsilon*p,
            "residual_quadratic_trace": t, "residual_quadratic_determinant": p*p,
            "geometric_Picard_rank_mod_p": 20,
            "Neron_Severi_discriminant_squareclass_mod_p": -squarefree_part(4*p*p-t*t),
        })
    assert [r["Neron_Severi_discriminant_squareclass_mod_p"] for r in records] == [-6, -2]
    return records


def surface_certificate():
    s, v = sp.symbols("s v")
    S = s*(s+12)
    d = -3*s*(s+4)
    xp, yg = -3*s*(s-4), 16*(s+12)*(s+16)
    xg = (s+12)*(s+16)
    def cubic(x, a, b):
        return x*(x-a)*(x-b)
    def same(a, b):
        assert sp.cancel(a-b) == 0
    same(yg**2, cubic(xg, S, S-64))
    same((4*s*(s-4))**2*d, cubic(xp, S, S-64))
    same(xp-S, -4*s**2)
    same(xp-S+64, -4*(s-4)*(s+4))
    same(xg-S, 16*(s+12))
    same(xg-S+64, 16*(s+16))
    D = v*v+3
    sv = -12/D
    a, b = -144*(v*v+2), -16*(4*v*v+9)*(v*v+6)
    x, y = -144*(v*v+6), -2304*v*(v*v+6)
    same(a, D**2*S.subs(s,sv))
    same(b, D**2*(S-64).subs(s,sv))
    same(a-b, 64*D**2)
    same(x, D**2*xp.subs(s,sv))
    same(y, D**3*(4*s*s*(s-4)*v).subs(s,sv))
    same(y*y, cubic(x,a,b))
    def double(point):
        X, Y = point
        m = sp.factor((3*X**2 - 2*(a+b)*X + a*b)/(2*Y))
        xx = sp.factor(m*m+a+b-2*X)
        return xx, sp.factor(m*(X-xx)-Y)
    def add(p1,p2):
        X,Y = p1
        U,V = p2
        m = sp.factor((V-Y)/(U-X))
        xx = sp.factor(m*m+a+b-X-U)
        return xx, sp.factor(m*(X-xx)-Y)
    p2 = double((x,y))
    p3 = add((x,y),p2)
    p6 = double(p3)
    same(p2[0], 4*(v**4+2*v*v-9)**2/v**2)
    h3 = v**8+4*v**6+22*v**4+180*v*v+81
    same(sp.denom(p3[0]), h3**2)
    assert sp.gcd(h3, sp.diff(h3,v)) == 1
    six_den = sp.Poly(sp.denom(p6[0]),v)
    Dpoly = sp.Poly(D,v)
    assert six_den.rem(Dpoly**2).is_zero and not six_den.rem(Dpoly**3).is_zero
    assert not sp.Poly(sp.numer(p6[0]),v).rem(Dpoly).is_zero
    # Trace of the torus parameter (r+k)/(r-k), where r^2=x-simple_root
    # and k^2=double_root-simple_root in a nodal fiber.
    def trace(r_squared,k_squared):
        return 2*(r_squared+k_squared)/(r_squared-k_squared)
    x2s = sp.factor((xp*xp-S*(S-64))**2/(4*cubic(xp,S,S-64)))
    same(x2s, -(s*s-8*s-24)**2/(3*s*(s+4)))
    torus_traces = {
        "at_4_for_2P": trace(x2s.subs(s,4)-64, -64),
        "at_-12_for_P": trace(xp.subs(s,-12)+64, 64),
        "at_-16_for_P": trace(xp.subs(s,-16)-64, -64),
        "at_infinity_for_P": trace(sp.Integer(-3), 1),
    }
    assert list(torus_traces.values()) == [sp.Rational(434,25), sp.Rational(14,9), sp.Rational(34,15), 1]
    root_disc = 4**3*2**6
    hG, hP = Fraction(1,2), Fraction(2)
    cover_disc = int((-1)**18 * root_disc*hG*hP/4**2)
    twist_disc = (-1)**18 * (4*4*2**3*4)//4**2
    assert cover_disc == 256 and twist_disc == 32
    # Columns of the four natural Kummer images G,P,T_S,T_{S-64}.
    # Rows use place parity on second coordinates at -12 and infinity,
    # followed by first coordinates at -16 and 4. Infinity v(s)=-1.
    parity = sp.Matrix([[1,0,1,0],[1,0,0,0],[1,0,0,1],[0,1,0,1]])
    assert parity.det()%2 == 1
    return {
        "geometric_Mordell_Weil_rank_base": 1, "geometric_Mordell_Weil_rank_cover": 2,
        "geometric_Mordell_Weil_rank_twist": 1,
        "torsion_invariants": [2,2], "cover_height_matrix": [["1/2","0"],["0","2"]],
        "cover_Neron_Severi_discriminant": cover_disc, "twist_Neron_Severi_discriminant": twist_disc,
        "geometric_Picard_rank_cover_and_twist": 19,
        "saturation_parity_matrix": parity.tolist(), "primitive_denominator_polynomial_n3": str(h3),
        "multiplicity_at_infinite_s_in_D6": 1,
        "nodal_torus_traces": {k:str(v) for k,v in torus_traces.items()},
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    receipt = {
        "two_prime_reductions": picard_certificate(),
        "elliptic_surfaces": surface_certificate(),
    }
    payload = json.dumps(receipt, indent=2, default=int) + "\n"
    if args.output:
        args.output.write_text(payload, encoding="utf-8")
    print(payload, end="")


if __name__ == "__main__":
    main()
