#!/usr/bin/env python3
"""Exact Abel-arc monodromy from polynomial collisions and the Hurwitz action."""

from itertools import combinations, groupby
from math import factorial
import sympy as sp


s = sp.Symbol("s")
S = s * (s + 12)
tracks = {"P": -3 * s * (s - 4), "A": 0 * s, "B": S, "C": S - 64}


def sorted_tracks(base):
    return sorted(tracks, key=lambda label: tracks[label].subs(s, base))


def positive_half_turn(order, puncture):
    """Return endpoint order, distinguished-arc matrix, and adjacent swaps.

    A contact of multiplicity k contributes one half rotation at each of
    the k collision scales. On either semicircle the rotation is positive.
    """
    order = order.copy()
    matrix = sp.eye(len(order))
    word = []

    def swap(i):
        nonlocal matrix
        sheet = 1 if order[i + 1] == "P" else -1
        local = sp.eye(len(order))
        local[i:i+2, i:i+2] = sp.Matrix([[1 - sheet, sheet], [1, 0]])
        matrix = matrix * local
        order[i], order[i + 1] = order[i + 1], order[i]
        word.append(i)

    def clusters(start, end, degree):
        # Equal Taylor coefficients at this scale form contiguous subclusters.
        def coefficient(label):
            return tracks[label].diff(s, degree).subs(s, puncture) / factorial(degree)

        groups = [list(group) for _, group in groupby(order[start:end], coefficient)]
        assert len(groups) == len({coefficient(group[0]) for group in groups})
        for group in groups:
            stop = start + len(group)
            if len(group) > 1:
                assert degree < 2  # The four distinct tracks have degree <= 2.
                # Garside positive half twist on the contiguous cluster.
                for last in range(stop - 1, start, -1):
                    for index in range(start, last):
                        swap(index)
                clusters(start, stop, degree + 1)
            start = stop

    clusters(0, len(order), 0)
    return order, matrix, word


def main():
    differences = [sp.Poly(tracks[a] - tracks[b], s) for a, b in combinations(tracks, 2)]
    roots = set()
    for difference in differences:
        rational_roots = difference.ground_roots()
        assert sum(rational_roots.values()) == difference.degree()
        roots.update(rational_roots)
    punctures = sorted(roots, reverse=True)
    assert punctures == [4, 0, -4, -12, -16]

    # Distinguished integrals, in the common basis (K, i Kc, U).
    base = sorted_tracks(8)
    assert base == list("PACB")
    values = sp.Matrix([[0, 0, 1], [0, 1, 0], [-1, 1, 0], [-1, 0, 0]])
    order = base
    stem = sp.eye(4)
    monodromies = {}
    for point in punctures:
        assert order == sorted_tracks(point + 1)
        across, first, word = positive_half_turn(order, point)
        assert across == sorted_tracks(point - 1)
        back, second, return_word = positive_half_turn(across, point)
        assert back == order
        continued = stem * first * second * stem.inv() * values
        # K = -I_B, i Kc = I_A, U = I_P.
        m = sp.Matrix.hstack(-continued[3, :].T, continued[1, :].T, continued[0, :].T)
        assert continued == values * m.T
        monodromies[point] = m
        print(f"{int(point):3}: {''.join(order)} -> {''.join(across)}, words {word}, {return_word}")
        order, stem = across, stem * first

    zero = monodromies[0]
    correction = -(zero[:2, :2] - zero[2, 2] * sp.eye(2)).inv() * zero[:2, 2]
    assert correction == sp.Matrix([-1, 0])
    gauge = sp.eye(3)
    gauge[:2, 2] = correction
    product = sp.eye(3)
    for point, m in monodromies.items():
        canonical = gauge.inv() * m * gauge
        product = product * canonical
        print(f"{int(point):3}: E={m[:2, :2].tolist()}, chi={m[2, 2]}, "
              f"raw={list(m[:2, 2])}, canonical={list(canonical[:2, 2])}")
        monodromies[point] = canonical
    assert product.inv()[:2, 2] == sp.Matrix([0, 4])

    physical_unit = 2 * sp.pi / sp.sqrt(3)
    scale = sp.simplify((16 * sp.pi * sp.I) * (sp.I * sp.sqrt(3) / 12) / physical_unit)
    assert scale == -2
    bc = monodromies[-4][:2, 2]
    answer = scale * sp.Matrix([bc[0], bc[1], monodromies[-12][1, 2], monodromies[-16][1, 2]])
    assert list(answer) == [0, 4, -4, -16]
    print("PASS: physical (b,c,e,g) in units 2*pi/sqrt(3) =", list(answer))


if __name__ == "__main__":
    main()
