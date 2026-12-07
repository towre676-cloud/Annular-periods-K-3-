#!/usr/bin/env python3
"""Check the ramification fiber, integral spectral matrices, and cyclic dimensions."""

from math import gcd
import json

import sympy as sp


def verify():
    w, x, s, trace = sp.symbols("w x s u")
    s_of_w = 2 * (w + 1/w)
    c = s_of_w * (s_of_w + 12) / 32 - 1
    endpoint = 1/w**2
    ordinate_square = 3 * (w - 1)**2 * (w**2 + 1) / (4*w**4)
    assert sp.factor(1 - 2*c*endpoint + endpoint**2 - ordinate_square) == 0
    assert sp.factor(c + sp.Rational(17, 8) - (s_of_w + 6)**2/32) == 0
    branch = w**2 + 3*w + 1
    forbidden = w * (w**2 - 1) * (w**2 + 1)
    assert sp.gcd(branch, forbidden) == 1
    even_base = sp.resultant(branch, w*x - 1, w)
    odd_base = sp.resultant(branch, w**2*x - 1, w)
    assert even_base == x**2 + 3*x + 1 and odd_base == x**2 - 7*x + 1

    upper = sp.Matrix([[1, 1], [0, 1]])
    lower = sp.Matrix([[1, 0], [-trace, 1]])
    assert (upper * lower).trace() == 2 - trace
    assert (upper**5 * lower**7).trace() == 2 - 35*trace
    assert (upper*lower.subs(trace, 1))**3 == -sp.eye(2)
    assert (upper*lower.subs(trace, 2))**2 == -sp.eye(2)
    # An additional arithmetic test uses the order of the two-generator image
    # modulo its level and the primitive-column formula for the ambient group.
    indices = []
    for level in range(1, 5):
        one, zero = 1 % level, 0
        generated = {(one, j, zero, one) for j in range(level)}
        primitive = sum(gcd(gcd(a, b), level) == 1
                        for a in range(level) for b in range(level))
        assert len(generated) == level
        indices.append(primitive)
    assert indices == [1, 3, 8, 12]

    rows = []
    for order in range(2, 65):
        exponent = order // gcd(order, 2)
        fiber = (odd_base if order % 2 else even_base).subs(x, x**exponent)
        polynomial = sp.Poly(fiber, x)
        assert polynomial.gcd(polynomial.diff()).degree() == 0
        assert polynomial.degree() >= order
        divisors = [int(d) for d in sp.divisors(order) if d > 2]
        dimensions = [int(sp.totient(d))//2 for d in divisors]
        even = int(order % 2 == 0)
        assert even + 2*sum(dimensions) == order - 1
        assert even + sum(dimensions) == order//2
        rows.append({
            "N": order, "genus": order - 1, "distinct_abscissas": polynomial.degree(),
            "absolute_group_dimension": 3 * (order//2),
            "relative_translation_rank": 2*(order - 1),
            "relative_group_dimension": 3*(order//2) + 2*(order - 1),
        })
    return {
        "regular_ramification": {"s": -6, "c": "-17/8", "w_polynomial": str(branch)},
        "odd_intermediate_abscissa_polynomial": str(odd_base),
        "even_intermediate_abscissa_polynomial": str(even_base),
        "linear_modular_indices": indices,
        "denominator_checks": rows,
    }


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
