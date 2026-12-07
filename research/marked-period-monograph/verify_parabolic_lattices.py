#!/usr/bin/env python3
"""Integral parabolic classes and their cup forms from the six marked generators.

Requires SymPy >= 1.14. The optional argument is the exact_generators.json
certificate of the rank-four elliptic--Kummer comparison.
"""
import argparse
from hashlib import sha256
import json
from math import gcd
from pathlib import Path

from sympy import Matrix, ZZ, diag, eye, kronecker_product, simplify, symbols, zeros
from sympy.matrices.normalforms import hermite_normal_form, smith_normal_form
from sympy.polys.matrices.normalforms import smith_normal_decomp

MARKS = ("4", "0", "-4", "-12", "-16", "infinity")
CHI5_GRAM = Matrix([[-2, 4, -2, 0], [4, 8, -2, 8],
                       [-2, -2, 0, -4], [0, 8, -4, 4]])
FIRST_GRAM = Matrix([[0, 2, 0], [2, -2, 0], [0, 0, -4]])
ALTERNATING = Matrix([[0, 1], [-1, 0]])


def column_hermite(matrix):
    return hermite_normal_form(Matrix(matrix.tolist()).to_DM().convert_to(ZZ).to_Matrix())


def integral_kernel(matrix):
    """Return an integral basis of the entire integer kernel, with a proof check."""
    domain_matrix = matrix.to_DM().convert_to(ZZ)
    diagonal, left, right = (
        part.to_Matrix() for part in smith_normal_decomp(domain_matrix)
    )
    assert left * matrix * right == diagonal
    assert abs(left.det()) == abs(right.det()) == 1
    return right[:, diagonal.rank():]


def normalized_lattice(generators, quotient):
    """Construct locally split cocycles with zero-meridian value zero."""
    actions, prefixes, images, conversions = [], [], [], []
    dimension = 2 * quotient[0].rows
    prefix = eye(dimension)
    for mark, generator, kummer in zip(MARKS, generators, quotient):
        elliptic = generator[2:, 2:]
        action = kronecker_product(elliptic, kummer.inv().T)
        actions.append(action)
        prefixes.append(prefix)
        if mark == "0":
            assert (action - eye(dimension)).det() != 0
            image = zeros(dimension, 0)
        else:
            image = column_hermite(action - eye(dimension))
        images.append(image)
        conversions.append(kronecker_product(eye(2), kummer.T))
        prefix *= action
    assert prefix == eye(dimension)
    relation = Matrix.hstack(*(p * c for p, c in zip(prefixes, images)))
    cocycles = diag(*images) * integral_kernel(relation)
    raw = diag(*conversions) * cocycles
    return actions, prefixes, cocycles, raw


def character_coordinates(raw, character):
    rows = lambda i: raw[i, :]
    if character == 5:
        return Matrix.vstack(rows(4)/2, rows(7)/2, rows(9)/4,
                             (rows(5) - rows(7))/4)
    return Matrix.vstack(rows(7)/2, rows(9)/4, (rows(1) - rows(7))/4)


def full_coordinates(raw):
    def entry(mark, row, column):
        return raw[4*MARKS.index(mark) + 2*row + column, :]
    a = entry("4", 1, 0)
    d, e = entry("-12", 1, 0), entry("-12", 1, 1)
    f, g = entry("-16", 1, 0), entry("-16", 1, 1)
    b, c = entry("-4", 0, 1), entry("-4", 1, 1)
    return Matrix.vstack(a/2, d/2, f/4, b/2, e/2, g/4, (c-e)/4)


def gram_matrix(actions, prefixes, cocycles):
    dimension, rank = actions[0].rows, cocycles.cols
    assert dimension == 2
    prefix_values = zeros(dimension, rank)
    gram = zeros(rank, rank)
    for index, (action, prefix) in enumerate(zip(actions, prefixes)):
        values = cocycles[2*index:2*index+2, :]
        primitives, parameters = (action-eye(2)).gauss_jordan_solve(values)
        primitives = primitives.xreplace(dict.fromkeys(parameters, 0))
        assert (action-eye(2))*primitives == values
        gram += prefix_values.T*ALTERNATING*prefix*values
        gram -= primitives.T*ALTERNATING*values
        prefix_values += prefix*values
    assert prefix_values == zeros(2, rank) and gram == gram.T
    return gram


def check_general_meridians(generators):
    """Check the product calculation symbolically for the whole infinite family."""
    m, a, b, c, d, e, f, g = symbols("m a b c d e f g", real=True)
    v = d - f/2 + m*(-c-3*e+g)/4
    k = 2*b+c-e+g
    raw = [Matrix([[v,b-e+g/2],[a,0]]),zeros(2),
           Matrix([[m*b/2,b],[m*c/2,c]]), Matrix([[-d,-e],[d,e]]),
           Matrix([[-f/2,-g/2],[f,g]]),
           Matrix([[-m*k/4,0],[a+m*b+m*c/2-d+f,k]])]
    basis_change = diag(m,1)
    product = eye(4)
    for generator, mixed in zip(generators, raw):
        block = diag(basis_change.inv()*generator[:2,:2]*basis_change, generator[2:,2:])
        block[2:,:2] = mixed
        product *= block
    assert simplify(product-eye(4)) == zeros(4)


def smith_factors(matrix):
    diagonal = smith_normal_form(matrix, domain=ZZ)
    return [abs(int(diagonal[i, i])) for i in range(diagonal.rank())]


def run(source):
    source_data = source.read_bytes()
    tables = json.loads(source_data)["generators"]
    generators = [Matrix(tables[mark]) for mark in MARKS]
    check_general_meridians(generators)
    character_results = {}
    for character, index, expected in [(1,0,FIRST_GRAM), (5,1,CHI5_GRAM)]:
        quotient = [Matrix([[g[index,index]]]) for g in generators]
        actions, prefixes, cocycles, raw = normalized_lattice(generators, quotient)
        coordinates = character_coordinates(raw, character)
        assert abs(coordinates.det()) == 1
        gram = gram_matrix(actions, prefixes, cocycles * coordinates.inv())
        assert gram == expected
        character_results[str(character)] = {
            "rank": gram.rows, "gram": gram.tolist(),
            "determinant": int(gram.det()),
            "smith_factors": smith_factors(gram),
        }
    indices = []
    for m in (1,2,3,4,5,6,8,12,13,16):
        basis_change = diag(m, 1)
        quotient = [basis_change.inv()*g[:2,:2]*basis_change for g in generators]
        _, _, _, raw = normalized_lattice(generators, quotient)
        coordinates = full_coordinates(raw)
        assert all(x.is_Integer for x in coordinates)
        if m % 2:
            assert all(x % 2 == 0 for x in coordinates[5,:]-coordinates[6,:])
            predicted_index = 2
        elif m % 4 == 0:
            assert all(x % 2 == 0 for x in coordinates[0,:]-coordinates[1,:])
            predicted_index = 2
        else:
            predicted_index = 1
        assert abs(coordinates.det()) == predicted_index
        physical = Matrix.vstack(*(Matrix(list(g[2:,:2]*basis_change)) for g in generators))
        physical_coefficients, _ = raw.gauss_jordan_solve(physical)
        assert all(x.is_Integer for x in physical_coefficients) == (m % 2 == 0)
        divisor = gcd(*(int(x) for x in physical_coefficients)) if m % 2 == 0 else None
        assert divisor == (None if m % 2 else 2 if m % 4 == 0 else 1)
        indices.append({"m":m, "index_in_seven_coordinates":predicted_index,
                        "physical_divisor":divisor,
                        "restriction_smith":smith_factors(coordinates[3:,:])})
    v = Matrix([0,-1,-2,1])
    orthogonal = Matrix([[1,0,0],[0,-1,0],[0,-2,2],[0,0,1]])
    assert v.T*CHI5_GRAM*orthogonal == zeros(1,3)
    kernel = integral_kernel(v.T*CHI5_GRAM)
    assert column_hermite(orthogonal) == column_hermite(kernel)
    assert (v.T*CHI5_GRAM*v)[0] == 4
    assert abs(Matrix.hstack(v,orthogonal).det()) == 2
    # Orthogonalize the first generator and shear the two-dimensional summand.
    orth_transform = Matrix([[1,-2,-2],[0,1,0],[0,1,1]])
    assert abs(orth_transform.det()) == 1
    gram = orthogonal.T*CHI5_GRAM*orthogonal
    assert orth_transform.T*gram*orth_transform == diag(-2,4,-4)
    return {"source_sha256":sha256(source_data).hexdigest(), "meridian_order":MARKS,
            "characters":character_results, "symbolic_product_for_all_m":True,
            "independent_normal_form_checks":indices, "half_class":list(v),
            "half_class_norm":4, "half_class_pairing_divisor":2,
            "orthogonal_bar_gram_diagonal":[-2,4,-4], "orthogonal_sum_index":2}


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Python assertions must be enabled")
    default = Path(__file__).resolve().parent.parent / "rank-four-kummer-elliptic" / "results" / "exact_generators.json"
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", nargs="?", type=Path, default=default)
    args = parser.parse_args()
    print(json.dumps(run(args.source), indent=2, default=int))
