# Rank-three elliptic–character comparison

The physical mixed-meridian constants of the restored connection are exactly $(2\pi/\sqrt3)(0,4,-4,-16)$. A moving nontorsion point on the Legendre curve realizes the extension. Its based Abel integrals compute all six meridians in the canonical zero-meridian splitting. The logarithmically weighted integral now gives the remaining three entries in the full extension. [Rank-four theorem](../rank-four-kummer-elliptic/README.md). [Theorem and arithmetic consequences](PHYSICAL_MIXED_MERIDIAN_THEOREM.md)

| Verification | Entry point | What the run establishes |
|---|---|---|
| Restored rational and integral algebra | [verify_rank3.py](verify_rank3.py) | Reconstructs the exact rational blocks, the splitting obstruction and the divisibility of the archived integer model |
| Restored finite-field calculation | [finite_pcurvature.py](finite_pcurvature.py) | Computes 18 exact samples of rank-three and rank-four $p$-curvature over five primes |
| Relative section | [verify_relative_section.py](verify_relative_section.py) | Checks the Picard–Fuchs boundary term, both components of (77.6), the lift, and the infinite-order specialization |
| Integral braid action | [verify_hurwitz_meridians.py](verify_hurwitz_meridians.py) | Derives the braids from the four coordinate polynomials and recovers the exact mixed entries |
| Validated transport | [certify_meridians.py](certify_meridians.py) | Recovers all six generators from the original differential system using the proved lattice and bounded Taylor remainders |
| Floating transport | [compare_mixed_transport.py](compare_mixed_transport.py) | Independent DOP853 diagnostic with circular meridians |

## Replay

From the repository root, use Python with assertions enabled. The exact symbolic programs need SymPy. The validated transport also needs python-flint. NumPy and SciPy are used only in the floating diagnostic.

```bash
cd research/rank-three-elliptic-character
python -m pip install sympy python-flint numpy scipy
python verify_rank3.py
python finite_pcurvature.py
python verify_relative_section.py
python verify_hurwitz_meridians.py
python certify_meridians.py
python compare_mixed_transport.py
```

The first two programs regenerate the original JSON receipts. The validated program writes JSON to stdout. The replay used SymPy 1.14.0, python-flint 0.9.0, NumPy 2.3.5 and SciPy 1.17.0. [Certified receipt](results/physical_meridians_certified.json) · [December replay output](results/physical_meridians_replay.txt)

## Frames and provenance

The literal positive algebraic character in (77.6) is $f_5$. Its column in the comparison frame of (77.7) is $16\pi i f_5$. The signed based meridians and this factor are specified in the proofs. [Kummer scale](KUMMER_COMPARISON_FRAME.md) · [Exact Hurwitz action](HURWITZ_MERIDIAN_PROOF.md)

The restored obstruction theorem records what was established on 4 November. The 7 December theorem identifies the physical rank-three comparison. The original identification of the marked connection with the selected physical threshold germ remains an inherited hypothesis. [Restored Section 77](RANK_THREE_PARABOLIC_OBSTRUCTION_THEOREM.md)
