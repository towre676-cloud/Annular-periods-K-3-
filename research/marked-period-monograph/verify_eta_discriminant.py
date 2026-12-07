#!/usr/bin/env python3
"""Recover the discriminant form of the repeated-character K3 from its sections."""

import json

import sympy as sp
from sympy.matrices.normalforms import smith_normal_form

# The last two fibers lie over -16, with w=-4i listed first.
fibers = [4, 8, 2, 2, 2, 2, 2, 2]
components = [
    [0, 2, 1, 1, 0, 0, 1, 1],  # G
    [1, 3, 0, 0, 0, 0, 1, 0],  # H
    [2, 4, 1, 1, 0, 0, 0, 0],  # T_S
    [0, 4, 0, 0, 1, 1, 1, 1],  # T_{S-64}
]
height = sp.zeros(4)
height[0, 0] = sp.Rational(1, 2)
height[0, 1] = height[1, 0] = sp.Rational(1, 4)
height[1, 1] = sp.Rational(7, 8)

# Order the generators as zero section, fiber, 16 simple components, four sections.
gram = sp.zeros(22)
gram[0, 0] = -2
gram[0, 1] = gram[1, 0] = 1
offset = 2
for place, size in enumerate(fibers):
    for component in range(1, size):
        index = offset + component - 1
        gram[index, index] = -2
        if component > 1:
            gram[index, index - 1] = gram[index - 1, index] = 1
        for section, row in enumerate(components, 18):
            if row[place] == component:
                gram[section, index] = gram[index, section] = 1
    offset += size - 1
assert offset == 18
for section, row in enumerate(components):
    index = 18 + section
    gram[1, index] = gram[index, 1] = 1
    gram[index, index] = -2
    for other in range(section):
        intersection = 2 - height[section, other]
        for a, b, size in zip(row, components[other], fibers):
            intersection -= sp.Rational(min(a, b) * (size - max(a, b)), size)
        assert intersection.is_Integer
        gram[index, other + 18] = gram[other + 18, index] = intersection

smith = list(map(int, smith_normal_form(gram, domain=sp.ZZ).diagonal()))
assert list(map(abs, smith)) == [1] * 18 + [4, 12, 0, 0]
vector = sp.Matrix([1, 2, 0, 2, 1, 1, 2, 2, 1, 0, 2, 1, 2, 2, 0, 0, 1, 2, 1, 1, 0, 0])
assert all(value % 3 == 0 for value in gram * vector)
assert ((vector.T * gram * vector)[0] / 9) % 2 == sp.Rational(2, 3)
print(json.dumps({
    "fibers": fibers,
    "component_table_G_H_TS_TC": components,
    "smith": smith,
    "order_three_vector_numerator": list(map(int, vector)),
    "NS_order_three_norm_mod_2": "2/3",
    "T_order_three_norm_mod_2": "4/3",
    "transcendental_Gram": [[4, 0], [0, 12]],
}, indent=2))
