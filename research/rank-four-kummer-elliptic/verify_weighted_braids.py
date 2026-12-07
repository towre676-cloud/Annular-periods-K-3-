#!/usr/bin/env python3
"""Exact weighted Abel monodromy, built from branch configurations and local sheets."""

import json
from pathlib import Path
import sys

import sympy as sp

HERE = Path(__file__).resolve().parent
RANK_THREE = HERE.parent / "rank-three-elliptic-character"
sys.path.insert(0, str(RANK_THREE))
from verify_hurwitz_meridians import positive_half_turn, s as parameter, sorted_tracks, tracks


def punctures():
    roots = set()
    labels = list(tracks)
    for i, label in enumerate(labels):
        for other in labels[:i]:
            difference = sp.Poly(tracks[label]-tracks[other], parameter)
            factors = difference.ground_roots()
            assert sum(factors.values()) == difference.degree()
            roots.update(factors)
    return sorted(roots, reverse=True)


def continue_word(labels, slots):
    # Sheet actions on (xi, log(-r)*xi/(pi*i)), with log(r)-pi*i
    # on the path from above. B and C stay 64 units apart.
    actions = {
        "P": sp.eye(2),
        "A": -sp.eye(2),
        "B": sp.Matrix([[-1, 0], [2, 1]]),
        "C": sp.diag(-1, 1),
    }
    order = list(labels)
    result = sp.eye(8)
    for left in slots:
        sheet = actions[order[left+1]]
        i = 2*left
        swap = sp.eye(8)
        swap[i:i+2, i:i+4] = (sp.eye(2)-sheet).row_join(sheet)
        swap[i+2:i+4, i:i+4] = sp.eye(2).row_join(sp.zeros(2))
        result = result*swap
        order[left], order[left+1] = order[left+1], order[left]
    return order, result


def geometric_generators():
    # Independent symbols (k,j,U,W,J_C,J_B), where k=K/sqrt(S),
    # j=i*K(1-m)/sqrt(S), U=I_P and W=J_P-J_A. Here J_A=k
    # by the endpoint integral. No values are used for J_C or J_B.
    arcs = sp.Matrix([
        [0, 0, 1, 0, 0, 0], [1, 0, 0, 1, 0, 0],  # P
        [0, 1, 0, 0, 0, 0], [1, 0, 0, 0, 0, 0],  # A
        [-1, 1, 0, 0, 0, 0], [0, 0, 0, 0, 1, 0], # C
        [-1, 0, 0, 0, 0, 0], [0, 0, 0, 0, 0, 1], # B
    ])
    base = sorted_tracks(8)
    assert base == list("PACB")
    order, stem = base, sp.eye(8)
    result = {}
    for p in punctures():
        assert order == sorted_tracks(p+1)
        across, _, upper_word = positive_half_turn(order, p)
        back, _, lower_word = positive_half_turn(across, p)
        assert across == sorted_tracks(p-1) and back == order
        upper_order, h = continue_word(order, upper_word)
        lower_order, g = continue_word(across, lower_word)
        assert upper_order == across and lower_order == order
        transported = stem*h*g*stem.inv()*arcs
        assert transported[3, :] == -transported[6, :]  # J_A = -I_B
        assert transported[4, :] == transported[2, :]+transported[6, :]
        basis = sp.Matrix.vstack(-transported[6, :], transported[2, :],
                                  transported[0, :], transported[1, :]-transported[3, :])
        assert basis[:, 4:] == sp.zeros(4, 2)
        result[int(p)] = basis[:, :4].T
        order, stem = across, stem*h
    return result


def as_rows(matrix):
    if not all(v.is_Integer for v in matrix):
        raise ValueError("nonintegral comparison matrix")
    return [[int(v) for v in row] for row in matrix.tolist()]


def compute():
    raw = geometric_generators()
    z = raw[0]
    assert z[2:, 2:] == -sp.eye(2)
    shear = -(z[:2, :2]+sp.eye(2)).inv()*z[:2, 2:]
    assert shear == sp.Matrix([[-1, -1], [0, 1]])
    gauge = sp.eye(4)
    gauge[:2, 2:] = shear
    # Column scale relative to kappa=2*pi/sqrt(3), in the geometric
    # order k,j,U,W. The two scales are (16*pi*i)*alpha/kappa and
    # (4*pi*i)*alpha/kappa respectively, alpha=i*sqrt(3)/12.
    alpha, kappa = sp.I*sp.sqrt(3)/12, 2*sp.pi/sp.sqrt(3)
    scale = sp.diag(1, 1, sp.simplify(16*sp.pi*sp.I*alpha/kappa),
                         sp.simplify(4*sp.pi*sp.I*alpha/kappa))
    assert scale == sp.diag(1, 1, -2, -sp.Rational(1, 2))
    physical = {}
    order = [3, 2, 0, 1]  # first Kummer, second Kummer, elliptic pair
    product = sp.eye(4)
    for p, m in raw.items():
        scaled = scale.inv()*gauge.inv()*m*gauge*scale
        physical[str(p)] = scaled.extract(order, order)
        product *= physical[str(p)]
    physical["infinity"] = product.inv()

    archive = json.loads((RANK_THREE/"source/integral_parabolic_candidate_certificate.json").read_text())
    for key, matrix in physical.items():
        entry = archive["infinity"] if key == "infinity" else archive["generators"][key]
        assert matrix == sp.Matrix(entry["M4"])
    a = physical["4"][3, 0]
    d = physical["-12"][3, 0]
    f = physical["-16"][3, 0]
    return {
        "method": "integral action on ordinary and log-weighted Abel arcs",
        "units_for_mixed_block": "2*pi/sqrt(3)",
        "geometric_zero_shear": as_rows(shear),
        "first_kummer_entries_a_d_f": [int(a), int(d), int(f)],
        "generators": {key: as_rows(m) for key, m in physical.items()},
    }


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with Python assertions enabled")
    print(json.dumps(compute(), indent=2))
