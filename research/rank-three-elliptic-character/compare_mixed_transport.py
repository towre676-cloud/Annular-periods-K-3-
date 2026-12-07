#!/usr/bin/env python3
"""Independent floating-point continuation of the physical rational rank-three ODE.

Dependencies: NumPy, SciPy and SymPy. The reported residuals are diagnostics.
The candidate certificate is read only after all five numerical integrations.
"""
import json
from pathlib import Path

import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
from scipy.special import ellipe, ellipk

from finite_pcurvature import A3, s


BASE = 6
PUNCTURES = (4, 0, -4, -12, -16)
CONNECTION = sp.lambdify(s, A3, "numpy")


def complete_k_prime(z):
    return (ellipe(z) / (1-z) - ellipk(z)) / (2*z)


def initial_frame():
    z = (BASE-4)*(BASE+16)/(BASE*(BASE+12))
    f = np.sqrt(1-z)/BASE
    f5 = np.sqrt(BASE/(BASE+4)**3)
    return np.array([
        [f5, 0, 0],
        [0, f*ellipk(z), 1j*f*ellipk(1-z)],
        [0, f*z*complete_k_prime(z), -1j*f*z*complete_k_prime(1-z)],
    ], dtype=complex)


def segment(start, end):
    return lambda t: (start + (end-start)*t, end-start)


def meridian(p, initial):
    first = BASE + 2j
    last = p + 1 + 2j
    entry = p + 1

    def circle(t):
        offset = np.exp(2j*np.pi*t)
        return p + offset, 2j*np.pi*offset

    path = (segment(BASE, first), segment(first, last), segment(last, entry),
            circle, segment(entry, last), segment(last, first), segment(first, BASE))
    state = initial.ravel()
    for leg in path:
        def rhs(t, y):
            z, dz = leg(t)
            return (dz*CONNECTION(z) @ y.reshape(3, 3)).ravel()

        result = solve_ivp(rhs, (0, 1), state, method="DOP853",
                           rtol=1e-13, atol=1e-16)
        if not result.success:
            raise RuntimeError(result.message)
        state = result.y[:, -1]

    return np.linalg.solve(initial, state.reshape(3, 3))


def main():
    initial = initial_frame()
    matrices = {p: meridian(p, initial) for p in PUNCTURES}
    zero = matrices[0]
    shear = np.linalg.solve(zero[1:, 1:]-zero[0, 0]*np.eye(2), -zero[1:, 0])
    filename = Path(__file__).parent / "source/integral_parabolic_candidate_certificate.json"
    expected = json.loads(filename.read_text())["generators"]
    kappa = 2*np.pi/np.sqrt(3)
    max_mixed = 0.
    max_diagonal = 0.
    for p, m in matrices.items():
        canonical = m[1:, 0] + (m[1:, 1:] - m[0, 0]*np.eye(2)) @ shear
        physical = 16j*np.pi * canonical
        ref = np.array(expected[str(p)]["M4"])[1:, 1:]
        delta = np.max(np.abs(physical - kappa*ref[1:, 0]))
        diag_delta = max(np.max(np.abs(m[1:, 1:] - ref[1:, 1:])), abs(m[0, 0]-ref[0, 0]))
        max_mixed = max(max_mixed, delta)
        max_diagonal = max(max_diagonal, diag_delta)
        print(f"s={p:3}   physical/kappa={physical/kappa}   mixed residual={delta:.3e}")
    print(f"Maximum absolute mixed residual: {max_mixed:.4e}")
    print(f"Maximum diagonal-block residual: {max_diagonal:.4e}")
    if not (max_mixed < 1e-8 and max_diagonal < 1e-10):
        raise ArithmeticError("Floating-point regression tolerance exceeded")


if __name__ == "__main__":
    main()
