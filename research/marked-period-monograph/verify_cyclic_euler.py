#!/usr/bin/env python3
"""Compare character-computed Euler polynomials with independent point counts."""

import json
from flint import fq_default_ctx

from cyclic_euler import euler_polynomial, field_element, quadratic


def count_points(order, prime, degree, c):
    field = fq_default_ctx(prime, degree, "q")
    count = 2  # Both points at infinity are rational.
    for number in range(prime**degree):
        x = field_element(field, number, prime, degree)
        y = x**order
        count += 1+quadratic(y*y-2*c*y+1)
    return count


def traces_from_euler(coefficients, length):
    traces = []
    for n in range(1, length+1):
        value = -n*coefficients[n]
        for i in range(1,n):
            value -= coefficients[i]*traces[n-i-1]
        traces.append(value)
    return traces


def verify():
    # Include nonsplit Frobenius orbits, physical c=4, and extra-symmetry fibers.
    cases = [(2,7,4),(3,5,2),(3,7,4),(4,3,0),(4,7,4),(5,3,0),
             (5,7,4),(5,11,4),(6,5,2),(7,3,0),(8,3,0),(9,5,2),(10,3,0)]
    rows = []
    for n,p,c in cases:
        result = euler_polynomial(n,p,c)
        degree = n-1
        while p**degree > 30_000:
            degree -= 1
        traces = traces_from_euler(result["euler_coefficients"],degree)
        counts = [count_points(n,p,j,c) for j in range(1,degree+1)]
        assert counts == [p**j+1-traces[j-1] for j in range(1,degree+1)]
        rows.append({"N":n,"p":p,"c":c,"L":result["euler_coefficients"],
                     "direct_extension_point_counts":counts,
                     "complete_check_from_point_counts":degree==n-1})
    return {"coefficient_order":"constant term first","cases":rows}


if __name__ == "__main__":
    print(json.dumps(verify(),indent=2))
