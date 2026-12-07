#!/usr/bin/env python3
"""Certify full symmetric Galois groups of primitive division factors."""
import argparse
import hashlib
import json
from pathlib import Path
from math import factorial, prod

from flint import nmod_poly
from sympy import primerange

from verify_torsion_specializations import evaluate_division_polynomials, positive_leading_primitive


def primitive_divisors(limit):
    variable, evaluated = evaluate_division_polynomials(limit)
    exact = {}
    for n in range(2,limit+1):
        numerator = positive_leading_primitive(evaluated[n])
        if n % 2 == 0:
            numerator *= variable+4
        for root in (0,4,-12,-16):
            while not numerator(root):
                numerator //= variable-root
        for m, divisor in exact.items():
            if n % m == 0:
                numerator, remainder = divmod(numerator, divisor)
                assert not remainder
        exact[n] = positive_leading_primitive(numerator)
    return exact


def certify(factor, prime_bound):
    degree = int(factor.degree())
    coefficients = [int(c) for c in factor]
    record = {"degree": degree,
              "coefficients_sha256_low_to_high_ascii_csv": hashlib.sha256(
                  ','.join(map(str,coefficients)).encode('ascii')).hexdigest()}
    # The integer factorization has already certified transitivity. Degrees <=2 follow.
    if degree <= 2:
        return record
    fixed_witness = transposition_witness = None
    for q in primerange(5,prime_bound):
        reduced = nmod_poly([c % q for c in coefficients], q)
        if reduced.degree() != degree or reduced.gcd(reduced.derivative()).degree() > 0:
            continue
        cycle = sorted(int(h.degree()) for h,e in reduced.factor()[1])
        if fixed_witness is None and cycle == [1,degree-1]:
            fixed_witness = {"prime": q,"cycle":cycle}
        if transposition_witness is None and cycle.count(2) == 1 and all(m==2 or m%2 for m in cycle):
            transposition_witness = {"prime":q,"cycle":cycle}
        if fixed_witness and transposition_witness:
            record["cycle_fixing_one_point"] = fixed_witness
            record["power_is_a_transposition"] = transposition_witness
            return record
    raise ValueError(f"no proof within search bound for factor of degree {degree}")


def certify_disjoint_discriminants(factors):
    """Independent discriminant quadratic characters via their Frobenius signs."""
    basis = {}
    witnesses = []
    for q in primerange(5, 15000):
        signs = []
        for coeffs in factors:
            reduced = nmod_poly([int(c) % q for c in coeffs], q)
            disc = int(reduced.discriminant())
            if reduced.degree() != len(coeffs)-1 or disc == 0:
                break
            signs.append(int(pow(disc,(q-1)//2,q) != 1))
        if len(signs) != len(factors):
            continue
        vector = sum(bit << i for i, bit in enumerate(signs))
        original = vector
        for i, pivot in sorted(basis.items(), reverse=True):
            if (vector >> i) & 1:
                vector ^= pivot
        if vector:
            basis[vector.bit_length()-1] = vector
            witnesses.append({"prime": q,"sign_vector_hex_factor_zero_low_bit": hex(original)})
        if len(basis) == len(factors):
            break
    assert len(basis) == len(factors)
    return witnesses


def run(limit, prime_bound):
    records = []
    nonlinear = []
    for n, primitive in primitive_divisors(limit).items():
        content, factors = primitive.factor()
        assert content == 1 and all(e==1 for h,e in factors)
        rebuilt = primitive**0
        for h,e in factors:
            rebuilt *= h**e
        assert rebuilt == primitive
        ordered = sorted((h for h,e in factors), key=lambda h:(h.degree(),list(h)))
        nonlinear.extend(list(h) for h in ordered if h.degree()>1)
        proofs = [certify(h, prime_bound) for h in ordered]
        records.append({"order":n, "factors":proofs})
    degrees = [len(f)-1 for f in nonlinear]
    return {"individual_groups": records, "number_nonlinear": len(degrees),
            "joint_splitting_degree_decimal_digits": len(str(prod(factorial(d) for d in degrees))),
            "independence_of_discriminant_characters": certify_disjoint_discriminants(nonlinear)}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--limit', type=int, default=20)
    parser.add_argument('--prime-bound', type=int, default=15000)
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError('Run with Python assertions enabled')
    data = json.dumps(run(args.limit,args.prime_bound), indent=2)+'\n'
    if args.output:
        args.output.write_text(data,encoding='utf-8')
    print(data,end='')
