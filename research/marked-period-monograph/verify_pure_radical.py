#!/usr/bin/env python3
"""Find 33 independent logarithms of actual words in the integral monodromy."""
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

from flint import fmpz_mat
import sympy as sp

from verify_group_geometry import BLOCKS, EDGES

HERE = Path(__file__).resolve().parent
DIGEST = "fb01fa29143d8271c08930e3fc76e5c71d0fe11dc61f6dbeaa7018a82d12f869"
PRIME = 1009


def inverse(a):
    numerator, denominator = a.inv().numer_denom()
    assert denominator == 1
    return numerator


def commutator(a, b):
    return a * b * inverse(a) * inverse(b)


def calculate(prime, exact=True):
    raw = (HERE.parent / "uncut-threshold-source" / "integer_rep.json").read_bytes()
    assert sha256(raw).hexdigest() == DIGEST
    matrices = {s: fmpz_mat([[int(x) for x in row] for row in table])
                for s, table in json.loads(raw)["rho"].items()}
    identity = fmpz_mat([[int(i == j) for j in range(11)] for i in range(11)])
    inverses = {s: inverse(a) for s, a in matrices.items()}
    assert all(abs(a.det()) == 1 for a in matrices.values())
    rows, echelon = [], {}

    def keep(row, name):
        vector = [int(x) % prime for x in row.entries()]
        for pivot in sorted(echelon):
            coeff = vector[pivot]
            if coeff:
                vector = [(v - coeff * e) % prime for v, e in zip(vector, echelon[pivot])]
        if any(vector):
            pivot = next(i for i, entry in enumerate(vector) if entry)
            scale = pow(vector[pivot], -1, prime)
            echelon[pivot] = [(x * scale) % prime for x in vector]
            rows.append((row, name))

    def retain_word(matrix, name):
        nil = matrix - identity
        assert nil ** 4 == fmpz_mat(11, 11), (name, (nil ** 4).rank(), (nil ** 5).rank())
        keep(6 * nil - 3 * nil ** 2 + 2 * nil ** 3, name)

    supports = [{"0", "1", "9"}, {"0", "-1", "-9"}, {"0", "4", "-12", "-16"}]
    for a, b in combinations(matrices, 2):
        if not any(a in block and b in block for block in supports):
            retain_word(commutator(matrices[a], matrices[b]), f"[{a},{b}]")
    corrected_four = matrices["4"] * inverses["-12"] * inverses["-16"] * matrices["-12"]
    retain_word(matrices["-4"] ** 2, "S^2")
    retain_word(corrected_four ** 2, "T^2")
    generators = {"A1": matrices["1"], "A2": matrices["9"],
                  "B1": matrices["-1"], "B2": matrices["-9"],
                  "C": matrices["0"] * inverses["-12"],
                  "D": matrices["-12"], "J": matrices["-16"],
                  "T": corrected_four, "S": matrices["-4"]}
    for n in range(-3, 4):
        c = generators["C"]
        power = c ** n if n >= 0 else inverse(c) ** (-n)
        for a in ("A1", "A2"):
            for b in ("B1", "B2"):
                shifted = power * generators[b] * inverse(power)
                retain_word(commutator(generators[a], shifted), f"[{a},C^{n} {b} C^{-n}]")
    for a, b in combinations(generators, 2):
        pair = {a, b}
        if pair & {"T", "S"} or (pair & {"D", "J"} and pair != {"D", "J"}):
            retain_word(commutator(generators[a], generators[b]), f"[{a},{b}]")
    cursor = 0
    while cursor < len(rows):
        row, word = rows[cursor]
        for s, a in matrices.items():
            keep(a * row * inverses[s], f"Ad({s}) {word}")
        cursor += 1
    if exact:
        assert len(rows) == 33
    def describe():
        if not exact:
            return {"independent_witnesses": len(rows)}
        columns = sorted(echelon)
        minor = fmpz_mat([[row.entries()[j] for j in columns] for row, _ in rows])
        determinant = int(minor.det())
        assert determinant % prime
        whole = fmpz_mat([row.entries() for row, _ in rows])
        # The final Smith factor detects loss of rank in the full rectangular array.
        smith = whole.snf()
        elementary = [int(smith[i, i]) for i in range(len(rows))]
        assert all(x > 0 for x in elementary)
        return {"witnesses": [word for _, word in rows], "minor_columns_zero_based": columns,
                "six_log_minor_determinant": str(determinant), "six_log_smith_factors": elementary,
                "last_smith_factorization": {str(p): int(v) for p, v in sp.factorint(elementary[-1]).items()}}

    pure = describe()
    for s, a in matrices.items():
        retain_word(a**2, f"({s})^2")
    while cursor < len(rows):
        row, word = rows[cursor]
        for s, a in matrices.items():
            keep(a * row * inverses[s], f"Ad({s}) {word}")
        cursor += 1
    if exact:
        assert len(rows) == 48
    return pure, describe()


def verify():
    pure, full = calculate(PRIME)
    candidates = set(pure["last_smith_factorization"]) | set(full["last_smith_factorization"])
    extra = {}
    for p in sorted(int(x) for x in candidates if int(x) > 3):
        a, b = calculate(p, exact=False)
        extra[str(p)] = [a["independent_witnesses"], b["independent_witnesses"]]
    dimensions = dict(BLOCKS)
    allowed = set(EDGES)
    for _ in BLOCKS:
        allowed |= {(a, d) for a, b in allowed for c, d in allowed if b == c}
    allowed -= {("P", "one"), ("M", "eta")}
    powers, degrees = allowed, []
    while powers:
        degrees.append(sum(dimensions[a] * dimensions[b] for a, b in powers))
        powers = {(a, d) for a, b in allowed for c, d in powers if b == c}
    center = {(a, b) for a, b in allowed if all(a != d and b != c for c, d in allowed)}
    assert degrees == [33, 12, 4] and center == {("P", "E"), ("one", "E")}
    return {"matrix_input_sha256": DIGEST, "row_convention": "archived right action",
            "prime_for_witness_selection": PRIME, "pure": pure, "full": full,
            "additional_modular_ranks": extra,
            "lower_central_dimensions": degrees, "center_dimension": 6,
            "coprime_congruence_factor_order": "l*(l^2-1)/2 per projective plane"}


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
