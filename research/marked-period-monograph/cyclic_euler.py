#!/usr/bin/env python3
"""Compute exact good-prime Euler polynomials of the rational-weight cyclic covers."""

import argparse
from functools import lru_cache
from math import gcd
import json

from flint import fmpz_poly, fq_default_ctx
import sympy as sp


def field_element(field, integer, prime, degree):
    digits = []
    for _ in range(degree):
        integer, digit = divmod(integer, prime)
        digits.append(digit)
    return field(digits)


@lru_cache(maxsize=32)
def finite_field(prime, degree):
    field = fq_default_ctx(prime, degree, "t")
    size = prime**degree
    prime_divisors = sp.factorint(size - 1)
    for integer in range(2, size):
        candidate = field_element(field, integer, prime, degree)
        if all(candidate**((size-1)//q) != field.one() for q in prime_divisors):
            return field, candidate
    raise ArithmeticError("No primitive element found")


def quadratic(value):
    return 0 if value.is_zero() else (1 if value.is_square() else -1)


def orbit_representatives(order, prime):
    remaining = {a for a in range(1, order) if gcd(a,order) == 1}
    result = []
    while remaining:
        a = min(remaining)
        orbit = []
        while a in remaining:
            remaining.remove(a)
            orbit.append(a)
            a = a*prime % order
        result.append(orbit)
    return result


def primitive_euler(order, prime, c, max_field_size):
    orbits = orbit_representatives(order, prime)
    degree = len(orbits[0])
    cardinality = prime**degree
    if cardinality > max_field_size:
        raise ValueError(f"Order {order} needs a field of size {cardinality}. "
                         "Increase --max-field-size to allow that enumeration.")
    field, generator = finite_field(prime, degree)
    counts = [0]*order
    value = field.one()
    two_c = field(2*c)
    for index in range(cardinality-1):
        counts[index % order] += quadratic(value*(value-two_c)+1)
        value *= generator
    assert value.is_one()
    x = sp.Symbol("x")
    modulus = sp.Poly(sp.cyclotomic_poly(order,x),x)
    cyclotomic = fmpz_poly([int(v) for v in reversed(modulus.all_coeffs())])
    product = [fmpz_poly([1])]
    traces = []
    for orbit in orbits:
        coefficients = [0]*order
        for exponent, count in enumerate(counts):
            coefficients[exponent*orbit[0] % order] -= count
        trace = fmpz_poly(coefficients) % cyclotomic
        traces.append({"characters": orbit, "trace_in_power_basis": list(map(int,trace))})
        result = [fmpz_poly() for _ in range(len(product)+2*degree)]
        for j, old in enumerate(product):
            result[j] += old
            result[j+degree] -= (trace*old) % cyclotomic
            result[j+2*degree] += cardinality*old
        product = [v % cyclotomic for v in result]
    if any(value.degree()>0 for value in product):
        raise ArithmeticError("Product has a non-rational cyclotomic coefficient")
    return {
        "character_order": order,
        "extension_degree": degree,
        "primitive_element_in_field_basis": [int(v) for v in generator.to_list()],
        "field_modulus": [int(v) for v in field.modulus()],
        "character_orbits": traces,
        "euler_coefficients": [int(v[0]) for v in product],
    }


def euler_polynomial(denominator, prime, c, max_field_size=1_000_000):
    if denominator < 2 or prime < 3 or not sp.isprime(prime):
        raise ValueError("Use N >= 2 and an odd prime p")
    if denominator % prime == 0 or (c*c-1) % prime == 0:
        raise ValueError("The model requires p not dividing N and c different from ±1 modulo p")
    factors = [primitive_euler(int(d),prime,c,max_field_size)
               for d in sp.divisors(denominator) if d>1]
    total = fmpz_poly([1])
    for factor in factors:
        total *= fmpz_poly(factor["euler_coefficients"])
    genus = denominator-1
    assert total.degree() == 2*genus
    assert all(prime**(genus-j)*total[j] == total[2*genus-j] for j in range(genus+1))
    return {"N": denominator, "p": prime, "c_mod_p": c % prime, "genus": genus,
            "primitive_factors": factors, "euler_coefficients": list(map(int,total)),
            "rational_point_count": prime+1+int(total[1])}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("N", type=int, help="degree of the cyclic cover")
    parser.add_argument("p", type=int, help="odd prime of good reduction")
    parser.add_argument("c", type=int, help="value of S/32-1 modulo p")
    parser.add_argument("--max-field-size", type=int, default=1_000_000)
    args = parser.parse_args()
    try:
        print(json.dumps(euler_polynomial(args.N, args.p, args.c, args.max_field_size),indent=2))
    except ValueError as exc:
        parser.error(str(exc))
